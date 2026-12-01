import DSS.HeatForm

/-!
# The λ = 2 mode solves the linearized inner equations (GAMMA.md §4; #1135, FORMAL.md row 10 (c))

Proposition 5 of the math paper, parts (i) and (ii), in the variables of `DSS.HeatForm`: ξ = ρ/(−t), θ = −ω ln(−t),
s = ρ²/2, the heat fields Y = y/√s, S = σ/(√2 s), C = c, and the residuals `E1`–`E3` (inner) and `A1`–`A3` (heat).

1. **The symmetries of the heat system** (Proposition 5 (i)). For every ε and every T, the triple
   Y(s + ε, T(t)), S(s + ε, T(t)), T′(t)C(s + ε, T(t)) has heat residuals T′(t) times the old ones at (s + ε, T(t))
   (`A1_reparam`, `A2_reparam`, `A3_reparam`), so it solves the heat system wherever the old triple does
   (`heat_reparam`, and on the quadrant `Heat_reparam` for ε ≥ 0 and T mapping t < 0 into t < 0). This covers the
   s-translation (T = id), the t-translation (T = t + b, b ≤ 0) and the reparametrizations. Under the scaling
   Y(s/a², t/a)/a, S(s/a², t/a)/a², C(s/a², t/a) the residuals pick up a⁻², a⁻³, a⁻² (`A1_scale`, …, `Heat_scale`).
2. **The family and its ε-derivative.** With η(t) = e^τP(θ) = P(θ(t))/(−t) (`eta`) and T_ε(t) = t + εη(t) (`Teps`),
   the inner fields of the transformed heat fields of (y, σ, c), at a point (ξ, θ) with ξ > 0, have ε-derivative at
   ε = 0 equal to e^{2τ} = 1/t² (`inv_tq_sq`) times
   Φ_y = (ξy_ξ − y)/ξ² + P·Xy, Φ_σ = (ξσ_ξ − 2σ)/ξ² + P·Xσ, Φ_c = c_ξ/ξ + (P + ωP′)c + P·Xc, X = ξ∂_ξ + ω∂_θ
   (`Xf`, `Phy`, `Phs`, `Phc`; `curve`, `fam_y`, `fam_s`, `fam_c`). These are eq:mode2 of the paper.
3. **The linearized inner equations** at growth rate λ for a perturbation e^{λτ}(u, v, w), τ = θ/ω (`LinE1`, `LinE2`,
   `LinE3`): for ω ≠ 0 and fields differentiable at (ξ, θ), e^{λτ} times each is the ε-derivative at ε = 0 of the
   residual of (y, σ, c) + εe^{λτ}(u, v, w) (`lin_E1`, `lin_E2`, `lin_E3`).
4. **The identities.** For y, σ, c C² on ξ > 0 and P differentiable at θ, at every ξ > 0,
   LinE_k(Φ) at λ = 2 is ((Pξ² + 1)/ξ)∂_ξE_k + Pω∂_θE_k + (P + ωP′ − m_k/ξ²)E_k with m = 2, 3, 2 (`lin1_eq`,
   `lin2_eq`, `lin3_eq`). They use Schwarz's theorem for y, σ and c (`comm2`).
5. **The λ = 2 mode.** If (y, σ, c) solves the inner system on ξ > 0, the residuals and their partial derivatives
   vanish there, so Φ solves the linearized inner equations at λ = 2 (`mode2`); `mode2_family` states it with the
   family of item 2.

Item 5 is proved by the identities of item 4, which hold for any C² fields; the family of item 2 is not
differentiated in ε inside the equations. Not proved here: that (y, σ, c) is the DSS solution and P the periodic
solution of P + ωP′ = −2F² (row 10 (b) proves that P exists), the regularity of the mode at ξ = 0 and its leading
profile f (eq:f), and part (iii) of Proposition 5, the Stokes multipliers.

Controls, false statements proved false: `control_lambda_one` (on the exact solution y = √2, σ = 0, c = ξ, the mode
does not solve the equations at λ = 1), `control_no_eta_prime` (Φ_c without ωP′c breaks the identity of `lin1_eq`),
`control_sigma_weight` (Φ_σ with ξσ_ξ − σ breaks `lin1_eq`), `control_m2` (`lin2_eq` with m₂ = 2) and
`control_minus_eta` (with T_ε(t) = t − εη(t) the ε-derivative of y has −P·Xy, not +P·Xy).
-/

namespace DSS.Lambda2Linear

open DSS.L2Operator (ps pt)
open DSS.L2Forcing (U2 line_s line_t near_s near_t)
open DSS.HeatForm
open Real Set Filter Topology

noncomputable section

/-! ## 1. The symmetries of the heat system -/

/-- Y(s + ε, T(t)): the s-shift by ε composed with the reparametrization T, for the scalars Y and S. -/
def Yr (ε : ℝ) (T : ℝ → ℝ) (Y : ℝ → ℝ → ℝ) (s t : ℝ) : ℝ := Y (s + ε) (T t)

/-- T′(t)·C(s + ε, T(t)). -/
def Cr (ε : ℝ) (T : ℝ → ℝ) (C : ℝ → ℝ → ℝ) (s t : ℝ) : ℝ := deriv T t * C (s + ε) (T t)

theorem pt_Yr {ε : ℝ} {T : ℝ → ℝ} {Y : ℝ → ℝ → ℝ} {s t : ℝ} (hT : DifferentiableAt ℝ T t)
    (hY : DifferentiableAt ℝ (fun x => Y (s + ε) x) (T t)) :
    pt (Yr ε T Y) s t = deriv T t * pt Y (s + ε) (T t) := by
  have h := hY.hasDerivAt.comp t hT.hasDerivAt
  rw [pt, show (fun x => Yr ε T Y s x) = (fun x => Y (s + ε) x) ∘ T from rfl, h.deriv, mul_comm]
  rfl

theorem ps_Yr (ε : ℝ) (T : ℝ → ℝ) (Y : ℝ → ℝ → ℝ) (s t : ℝ) : ps (Yr ε T Y) s t = ps Y (s + ε) (T t) :=
  deriv_comp_add_const (f := fun x => Y x (T t)) ε s

theorem ps_Cr (ε : ℝ) (T : ℝ → ℝ) (C : ℝ → ℝ → ℝ) (s t : ℝ) :
    ps (Cr ε T C) s t = deriv T t * ps C (s + ε) (T t) := by
  show deriv (fun x => deriv T t * C (x + ε) (T t)) s = _
  rw [deriv_const_mul_field']
  exact congrArg _ (deriv_comp_add_const (f := fun x => C x (T t)) ε s)

/-- Y_t − CS of the new triple is T′ times the old residual at (s + ε, T(t)). -/
theorem A1_reparam {ε : ℝ} {T : ℝ → ℝ} {Y S C : ℝ → ℝ → ℝ} {s t : ℝ} (hT : DifferentiableAt ℝ T t)
    (hY : DifferentiableAt ℝ (fun x => Y (s + ε) x) (T t)) :
    A1 (Yr ε T Y) (Yr ε T S) (Cr ε T C) s t = deriv T t * A1 Y S C (s + ε) (T t) := by
  rw [A1, A1, pt_Yr hT hY, Yr, Cr]
  ring

/-- S_t − C(Y_s + Y³/4) of the new triple is T′ times the old residual. -/
theorem A2_reparam {ε : ℝ} {T : ℝ → ℝ} {Y S C : ℝ → ℝ → ℝ} {s t : ℝ} (hT : DifferentiableAt ℝ T t)
    (hS : DifferentiableAt ℝ (fun x => S (s + ε) x) (T t)) :
    A2 (Yr ε T Y) (Yr ε T S) (Cr ε T C) s t = deriv T t * A2 Y S C (s + ε) (T t) := by
  rw [A2, A2, pt_Yr hT hS, ps_Yr, Yr, Cr]
  ring

/-- C_s − CY²/4 of the new triple is T′ times the old residual. -/
theorem A3_reparam (ε : ℝ) (T : ℝ → ℝ) (Y C : ℝ → ℝ → ℝ) (s t : ℝ) :
    A3 (Yr ε T Y) (Cr ε T C) s t = deriv T t * A3 Y C (s + ε) (T t) := by
  rw [A3, A3, ps_Cr, Yr, Cr]
  ring

/-- Where the old triple solves the heat system at (s + ε, T(t)), the new one solves it at (s, t). -/
theorem heat_reparam {ε : ℝ} {T : ℝ → ℝ} {Y S C : ℝ → ℝ → ℝ} {s t : ℝ} (hT : DifferentiableAt ℝ T t)
    (hY : DifferentiableAt ℝ (fun x => Y (s + ε) x) (T t)) (hS : DifferentiableAt ℝ (fun x => S (s + ε) x) (T t))
    (h : A1 Y S C (s + ε) (T t) = 0 ∧ A2 Y S C (s + ε) (T t) = 0 ∧ A3 Y C (s + ε) (T t) = 0) :
    A1 (Yr ε T Y) (Yr ε T S) (Cr ε T C) s t = 0 ∧ A2 (Yr ε T Y) (Yr ε T S) (Cr ε T C) s t = 0 ∧
      A3 (Yr ε T Y) (Cr ε T C) s t = 0 := by
  rw [A1_reparam hT hY, A2_reparam hT hS, A3_reparam, h.1, h.2.1, h.2.2]
  simp

theorem diff_line_t {F : ℝ → ℝ → ℝ} {s t : ℝ} (h : DifferentiableAt ℝ (U2 F) (s, t)) :
    DifferentiableAt ℝ (fun x => F s x) t :=
  (line_t h).differentiableAt

theorem diff_line_s {F : ℝ → ℝ → ℝ} {s t : ℝ} (h : DifferentiableAt ℝ (U2 F) (s, t)) :
    DifferentiableAt ℝ (fun x => F x t) s :=
  (line_s h).differentiableAt

/-- On the quadrant: s-translation by ε ≥ 0 composed with a reparametrization T that maps t < 0 into t < 0 maps
solutions of the heat system to solutions. -/
theorem Heat_reparam {ε : ℝ} (hε : 0 ≤ ε) {T : ℝ → ℝ} (hT : ∀ t < 0, DifferentiableAt ℝ T t)
    (hTneg : ∀ t < 0, T t < 0) {Y S C : ℝ → ℝ → ℝ} (hY : DiffQ Y) (hS : DiffQ S) (h : Heat Y S C) :
    Heat (Yr ε T Y) (Yr ε T S) (Cr ε T C) := by
  intro s t hs ht
  have hs' : 0 < s + ε := by linarith
  exact heat_reparam (hT t ht) (diff_line_t (hY _ _ hs' (hTneg t ht))) (diff_line_t (hS _ _ hs' (hTneg t ht)))
    (h _ _ hs' (hTneg t ht))

/-- Y(s/a², t/a)/a. -/
def Ya (a : ℝ) (Y : ℝ → ℝ → ℝ) (s t : ℝ) : ℝ := Y (s / a ^ 2) (t / a) / a

/-- S(s/a², t/a)/a². -/
def Sa (a : ℝ) (S : ℝ → ℝ → ℝ) (s t : ℝ) : ℝ := S (s / a ^ 2) (t / a) / a ^ 2

/-- C(s/a², t/a). -/
def Ca (a : ℝ) (C : ℝ → ℝ → ℝ) (s t : ℝ) : ℝ := C (s / a ^ 2) (t / a)

theorem pt_scale {a : ℝ} {F : ℝ → ℝ → ℝ} {s t : ℝ} (hF : DifferentiableAt ℝ (fun x => F (s / a ^ 2) x) (t / a)) :
    deriv (fun x => F (s / a ^ 2) (x / a)) t = pt F (s / a ^ 2) (t / a) / a := by
  have h := hF.hasDerivAt.comp t ((hasDerivAt_id' t).div_const a)
  rw [show (fun x => F (s / a ^ 2) (x / a)) = (fun x => F (s / a ^ 2) x) ∘ (fun x => x / a) from rfl, h.deriv]
  simp only [pt]
  ring

theorem ps_scale {a : ℝ} {F : ℝ → ℝ → ℝ} {s t : ℝ} (hF : DifferentiableAt ℝ (fun x => F x (t / a)) (s / a ^ 2)) :
    deriv (fun x => F (x / a ^ 2) (t / a)) s = ps F (s / a ^ 2) (t / a) / a ^ 2 := by
  have h := hF.hasDerivAt.comp s ((hasDerivAt_id' s).div_const (a ^ 2))
  rw [show (fun x => F (x / a ^ 2) (t / a)) = (fun x => F x (t / a)) ∘ (fun x => x / a ^ 2) from rfl, h.deriv]
  simp only [ps]
  ring

theorem A1_scale {a : ℝ} (ha : a ≠ 0) {Y S C : ℝ → ℝ → ℝ} {s t : ℝ}
    (hY : DifferentiableAt ℝ (fun x => Y (s / a ^ 2) x) (t / a)) :
    A1 (Ya a Y) (Sa a S) (Ca a C) s t = A1 Y S C (s / a ^ 2) (t / a) / a ^ 2 := by
  have e : pt (Ya a Y) s t = deriv (fun x => Y (s / a ^ 2) (x / a)) t / a := by
    show deriv (fun x => Y (s / a ^ 2) (x / a) / a) t = _
    rw [deriv_div_const]
  rw [A1, A1, e, pt_scale hY, Sa, Ca]
  field_simp

theorem A2_scale {a : ℝ} (ha : a ≠ 0) {Y S C : ℝ → ℝ → ℝ} {s t : ℝ}
    (hS : DifferentiableAt ℝ (fun x => S (s / a ^ 2) x) (t / a))
    (hY : DifferentiableAt ℝ (fun x => Y x (t / a)) (s / a ^ 2)) :
    A2 (Ya a Y) (Sa a S) (Ca a C) s t = A2 Y S C (s / a ^ 2) (t / a) / a ^ 3 := by
  have e1 : pt (Sa a S) s t = deriv (fun x => S (s / a ^ 2) (x / a)) t / a ^ 2 := by
    show deriv (fun x => S (s / a ^ 2) (x / a) / a ^ 2) t = _
    rw [deriv_div_const]
  have e2 : ps (Ya a Y) s t = deriv (fun x => Y (x / a ^ 2) (t / a)) s / a := by
    show deriv (fun x => Y (x / a ^ 2) (t / a) / a) s = _
    rw [deriv_div_const]
  rw [A2, A2, e1, e2, pt_scale hS, ps_scale hY, Ya, Ca]
  field_simp

theorem A3_scale {a : ℝ} (ha : a ≠ 0) {Y C : ℝ → ℝ → ℝ} {s t : ℝ}
    (hC : DifferentiableAt ℝ (fun x => C x (t / a)) (s / a ^ 2)) :
    A3 (Ya a Y) (Ca a C) s t = A3 Y C (s / a ^ 2) (t / a) / a ^ 2 := by
  have e : ps (Ca a C) s t = deriv (fun x => C (x / a ^ 2) (t / a)) s := rfl
  rw [A3, A3, e, ps_scale hC, Ya, Ca]
  field_simp

/-- For a > 0 the scaling maps solutions of the heat system on the quadrant to solutions. -/
theorem Heat_scale {a : ℝ} (ha : 0 < a) {Y S C : ℝ → ℝ → ℝ} (hY : DiffQ Y) (hS : DiffQ S) (hC : DiffQ C)
    (h : Heat Y S C) : Heat (Ya a Y) (Sa a S) (Ca a C) := by
  intro s t hs ht
  have hs' : 0 < s / a ^ 2 := by positivity
  have ht' : t / a < 0 := div_neg_of_neg_of_pos ht ha
  obtain ⟨h1, h2, h3⟩ := h _ _ hs' ht'
  rw [A1_scale ha.ne' (diff_line_t (hY _ _ hs' ht')),
    A2_scale ha.ne' (diff_line_t (hS _ _ hs' ht')) (diff_line_s (hY _ _ hs' ht')),
    A3_scale ha.ne' (diff_line_s (hC _ _ hs' ht')), h1, h2, h3]
  simp

/-! ## 2. Fields C² on the half-plane ξ > 0 -/

/-- The half-plane ξ > 0. -/
def H : Set (ℝ × ℝ) := {p | 0 < p.1}

theorem isOpen_H : IsOpen H := isOpen_lt continuous_const continuous_fst

/-- f is C² on ξ > 0. -/
def C2 (f : ℝ → ℝ → ℝ) : Prop := ContDiffOn ℝ 2 (U2 f) H

theorem cdAt {n : WithTop ℕ∞} {f : ℝ → ℝ → ℝ} (hf : ContDiffOn ℝ n (U2 f) H) {ξ θ : ℝ} (hξ : 0 < ξ) :
    ContDiffAt ℝ n (U2 f) (ξ, θ) :=
  hf.contDiffAt (isOpen_H.mem_nhds hξ)

theorem hps {n : WithTop ℕ∞} (hn : n ≠ 0) {f : ℝ → ℝ → ℝ} (hf : ContDiffOn ℝ n (U2 f) H) {ξ θ : ℝ}
    (hξ : 0 < ξ) : HasDerivAt (fun x => f x θ) (ps f ξ θ) ξ := by
  have d := line_s ((cdAt hf (θ := θ) hξ).differentiableAt hn)
  rw [show ps f ξ θ = fderiv ℝ (U2 f) (ξ, θ) (1, 0) from d.deriv]
  exact d

theorem hpt {n : WithTop ℕ∞} (hn : n ≠ 0) {f : ℝ → ℝ → ℝ} (hf : ContDiffOn ℝ n (U2 f) H) {ξ θ : ℝ}
    (hξ : 0 < ξ) : HasDerivAt (fun x => f ξ x) (pt f ξ θ) θ := by
  have d := line_t ((cdAt hf (θ := θ) hξ).differentiableAt hn)
  rw [show pt f ξ θ = fderiv ℝ (U2 f) (ξ, θ) (0, 1) from d.deriv]
  exact d

theorem c1_ps {f : ℝ → ℝ → ℝ} (hf : C2 f) : ContDiffOn ℝ 1 (U2 (ps f)) H := by
  have hd : ContDiffOn ℝ 1 (fun p => fderiv ℝ (U2 f) p ((1 : ℝ), (0 : ℝ))) H :=
    (hf.fderiv_of_isOpen isOpen_H (by norm_num)).clm_apply contDiffOn_const
  refine hd.congr fun p hp => ?_
  exact (line_s ((cdAt hf (ξ := p.1) (θ := p.2) hp).differentiableAt (by norm_num))).deriv

theorem c1_pt {f : ℝ → ℝ → ℝ} (hf : C2 f) : ContDiffOn ℝ 1 (U2 (pt f)) H := by
  have hd : ContDiffOn ℝ 1 (fun p => fderiv ℝ (U2 f) p ((0 : ℝ), (1 : ℝ))) H :=
    (hf.fderiv_of_isOpen isOpen_H (by norm_num)).clm_apply contDiffOn_const
  refine hd.congr fun p hp => ?_
  exact (line_t ((cdAt hf (ξ := p.1) (θ := p.2) hp).differentiableAt (by norm_num))).deriv

/-- Schwarz's theorem for a field C² on ξ > 0. -/
theorem comm2 {f : ℝ → ℝ → ℝ} (hf : C2 f) {ξ θ : ℝ} (hξ : 0 < ξ) : ps (pt f) ξ θ = pt (ps f) ξ θ := by
  have hG := cdAt hf (θ := θ) hξ
  have h2 : DifferentiableAt ℝ (fderiv ℝ (U2 f)) (ξ, θ) :=
    (hG.fderiv_right (m := 1) (by norm_num)).differentiableAt one_ne_zero
  have k : ∀ w : ℝ × ℝ, HasFDerivAt (fun p => fderiv ℝ (U2 f) p w) ((fderiv ℝ (fderiv ℝ (U2 f)) (ξ, θ)).flip w)
      (ξ, θ) := by
    intro w
    simpa using h2.hasFDerivAt.clm_apply (hasFDerivAt_const w (ξ, θ))
  have e1 : ps (pt f) ξ θ = fderiv ℝ (fderiv ℝ (U2 f)) (ξ, θ) (1, 0) (0, 1) := by
    have d := (k (0, 1)).comp_hasDerivAt ξ ((hasDerivAt_id' ξ).prodMk (hasDerivAt_const ξ θ))
    have ev : (fun x => pt f x θ) =ᶠ[𝓝 ξ] (fun x => fderiv ℝ (U2 f) (x, θ) (0, 1)) := by
      filter_upwards [near_s isOpen_H (show (ξ, θ) ∈ H from hξ)] with x hx
      exact (line_t ((cdAt hf (ξ := x) (θ := θ) hx).differentiableAt (by norm_num))).deriv
    exact (d.congr_of_eventuallyEq ev).deriv.trans (ContinuousLinearMap.flip_apply _ _ _)
  have e2 : pt (ps f) ξ θ = fderiv ℝ (fderiv ℝ (U2 f)) (ξ, θ) (0, 1) (1, 0) := by
    have d := (k (1, 0)).comp_hasDerivAt θ ((hasDerivAt_const θ ξ).prodMk (hasDerivAt_id' θ))
    have ev : (fun x => ps f ξ x) =ᶠ[𝓝 θ] (fun x => fderiv ℝ (U2 f) (ξ, x) (1, 0)) := by
      filter_upwards [near_t isOpen_H (show (ξ, θ) ∈ H from hξ)] with x hx
      exact (line_s ((cdAt hf (ξ := ξ) (θ := x) hx).differentiableAt (by norm_num))).deriv
    exact (d.congr_of_eventuallyEq ev).deriv.trans (ContinuousLinearMap.flip_apply _ _ _)
  rw [e1, e2]
  exact hG.isSymmSndFDerivAt (by simp) _ _

theorem hasDerivAt_sq_id (x : ℝ) : HasDerivAt (fun x : ℝ => x ^ 2) (2 * x) x := by
  simpa using hasDerivAt_pow 2 x

theorem sqD {f : ℝ → ℝ} {f' x : ℝ} (h : HasDerivAt f f' x) : HasDerivAt (fun x => f x ^ 2) (2 * f x * f') x := by
  simpa using h.fun_pow 2

/-! ## 3. The mode and the linearized inner equations -/

/-- X f = ξf_ξ + ωf_θ. -/
def Xf (ω : ℝ) (f : ℝ → ℝ → ℝ) (ξ θ : ℝ) : ℝ := ξ * ps f ξ θ + ω * pt f ξ θ

/-- Φ_y = (ξy_ξ − y)/ξ² + P·Xy. -/
def Phy (ω : ℝ) (P : ℝ → ℝ) (y : ℝ → ℝ → ℝ) (ξ θ : ℝ) : ℝ := (ξ * ps y ξ θ - y ξ θ) / ξ ^ 2 + P θ * Xf ω y ξ θ

/-- Φ_σ = (ξσ_ξ − 2σ)/ξ² + P·Xσ. -/
def Phs (ω : ℝ) (P : ℝ → ℝ) (σ : ℝ → ℝ → ℝ) (ξ θ : ℝ) : ℝ :=
  (ξ * ps σ ξ θ - 2 * σ ξ θ) / ξ ^ 2 + P θ * Xf ω σ ξ θ

/-- Φ_c = c_ξ/ξ + (P + ωP′)c + P·Xc. -/
def Phc (ω : ℝ) (P : ℝ → ℝ) (c : ℝ → ℝ → ℝ) (ξ θ : ℝ) : ℝ :=
  ps c ξ θ / ξ + (P θ + ω * deriv P θ) * c ξ θ + P θ * Xf ω c ξ θ

/-- Lu + λξu − (wσ + cv): the first inner equation linearized at (y, σ, c) along e^{λτ}(u, v, w). -/
def LinE1 (ω l : ℝ) (σ c u v w : ℝ → ℝ → ℝ) (ξ θ : ℝ) : ℝ :=
  L ω u ξ θ + l * ξ * u ξ θ - (w ξ θ * σ ξ θ + c ξ θ * v ξ θ)

/-- Lv + λξv − w(ξy_ξ + (y²/2 − 1)y) − c(ξu_ξ + (3y²/2 − 1)u). -/
def LinE2 (ω l : ℝ) (y c u v w : ℝ → ℝ → ℝ) (ξ θ : ℝ) : ℝ :=
  L ω v ξ θ + l * ξ * v ξ θ - (w ξ θ * (ξ * ps y ξ θ + (y ξ θ ^ 2 / 2 - 1) * y ξ θ) +
    c ξ θ * (ξ * ps u ξ θ + (3 * y ξ θ ^ 2 / 2 - 1) * u ξ θ))

/-- ξw_ξ − wy²/2 − cyu. -/
def LinE3 (y c u w : ℝ → ℝ → ℝ) (ξ θ : ℝ) : ℝ := ξ * ps w ξ θ - (w ξ θ * y ξ θ ^ 2 / 2 + c ξ θ * y ξ θ * u ξ θ)

/-! ## 4. The identities -/

theorem lin1_eq {ω : ℝ} {P : ℝ → ℝ} {y σ c : ℝ → ℝ → ℝ} (hy : C2 y) (hσ : C2 σ) (hc : C2 c) {ξ θ : ℝ}
    (hξ : 0 < ξ) (hP : DifferentiableAt ℝ P θ) :
    LinE1 ω 2 σ c (Phy ω P y) (Phs ω P σ) (Phc ω P c) ξ θ =
      (P θ * ξ + 1 / ξ) * ps (E1 ω y σ c) ξ θ + P θ * ω * pt (E1 ω y σ c) ξ θ +
        (P θ + ω * deriv P θ - 2 / ξ ^ 2) * E1 ω y σ c ξ θ := by
  have hξ0 : ξ ≠ 0 := hξ.ne'
  have y_x := hps (by norm_num) hy (θ := θ) hξ
  have y_t := hpt (by norm_num) hy (θ := θ) hξ
  have yx_x := hps one_ne_zero (c1_ps hy) (θ := θ) hξ
  have yx_t := hpt one_ne_zero (c1_ps hy) (θ := θ) hξ
  have yt_x := hps one_ne_zero (c1_pt hy) (θ := θ) hξ
  have yt_t := hpt one_ne_zero (c1_pt hy) (θ := θ) hξ
  have s_x := hps (by norm_num) hσ (θ := θ) hξ
  have s_t := hpt (by norm_num) hσ (θ := θ) hξ
  have c_x := hps (by norm_num) hc (θ := θ) hξ
  have c_t := hpt (by norm_num) hc (θ := θ) hξ
  have ePx : ps (Phy ω P y) ξ θ = _ :=
    (((((hasDerivAt_id' ξ).mul yx_x).sub y_x).div (hasDerivAt_sq_id ξ) (pow_ne_zero 2 hξ0)).add
      ((((hasDerivAt_id' ξ).mul yx_x).add (yt_x.const_mul ω)).const_mul (P θ))).deriv
  have ePt : pt (Phy ω P y) ξ θ = _ :=
    ((((yx_t.const_mul ξ).sub y_t).div_const (ξ ^ 2)).add
      (hP.hasDerivAt.mul ((yx_t.const_mul ξ).add (yt_t.const_mul ω)))).deriv
  have eEx : ps (E1 ω y σ c) ξ θ = _ :=
    ((((hasDerivAt_sq_id ξ).mul yx_x).add (((hasDerivAt_id' ξ).const_mul ω).mul yt_x)).sub (c_x.mul s_x)).deriv
  have eEt : pt (E1 ω y σ c) ξ θ = _ :=
    (((yx_t.const_mul (ξ ^ 2)).add (yt_t.const_mul (ω * ξ))).sub (c_t.mul s_t)).deriv
  simp only [LinE1, L]
  rw [ePx, ePt, eEx, eEt]
  simp only [Phy, Phs, Phc, Xf, E1, L, Pi.mul_apply, Pi.sub_apply, Pi.add_apply]
  rw [comm2 hy hξ]
  field_simp
  ring

theorem lin2_eq {ω : ℝ} {P : ℝ → ℝ} {y σ c : ℝ → ℝ → ℝ} (hy : C2 y) (hσ : C2 σ) (hc : C2 c) {ξ θ : ℝ}
    (hξ : 0 < ξ) (hP : DifferentiableAt ℝ P θ) :
    LinE2 ω 2 y c (Phy ω P y) (Phs ω P σ) (Phc ω P c) ξ θ =
      (P θ * ξ + 1 / ξ) * ps (E2 ω y σ c) ξ θ + P θ * ω * pt (E2 ω y σ c) ξ θ +
        (P θ + ω * deriv P θ - 3 / ξ ^ 2) * E2 ω y σ c ξ θ := by
  have hξ0 : ξ ≠ 0 := hξ.ne'
  have y_x := hps (by norm_num) hy (θ := θ) hξ
  have y_t := hpt (by norm_num) hy (θ := θ) hξ
  have yx_x := hps one_ne_zero (c1_ps hy) (θ := θ) hξ
  have yx_t := hpt one_ne_zero (c1_ps hy) (θ := θ) hξ
  have yt_x := hps one_ne_zero (c1_pt hy) (θ := θ) hξ
  have s_x := hps (by norm_num) hσ (θ := θ) hξ
  have s_t := hpt (by norm_num) hσ (θ := θ) hξ
  have sx_x := hps one_ne_zero (c1_ps hσ) (θ := θ) hξ
  have sx_t := hpt one_ne_zero (c1_ps hσ) (θ := θ) hξ
  have st_x := hps one_ne_zero (c1_pt hσ) (θ := θ) hξ
  have st_t := hpt one_ne_zero (c1_pt hσ) (θ := θ) hξ
  have c_x := hps (by norm_num) hc (θ := θ) hξ
  have c_t := hpt (by norm_num) hc (θ := θ) hξ
  have eYx : ps (Phy ω P y) ξ θ = _ :=
    (((((hasDerivAt_id' ξ).mul yx_x).sub y_x).div (hasDerivAt_sq_id ξ) (pow_ne_zero 2 hξ0)).add
      ((((hasDerivAt_id' ξ).mul yx_x).add (yt_x.const_mul ω)).const_mul (P θ))).deriv
  have eSx : ps (Phs ω P σ) ξ θ = _ :=
    (((((hasDerivAt_id' ξ).mul sx_x).sub (s_x.const_mul 2)).div (hasDerivAt_sq_id ξ) (pow_ne_zero 2 hξ0)).add
      ((((hasDerivAt_id' ξ).mul sx_x).add (st_x.const_mul ω)).const_mul (P θ))).deriv
  have eSt : pt (Phs ω P σ) ξ θ = _ :=
    ((((sx_t.const_mul ξ).sub (s_t.const_mul 2)).div_const (ξ ^ 2)).add
      (hP.hasDerivAt.mul ((sx_t.const_mul ξ).add (st_t.const_mul ω)))).deriv
  have eEx : ps (E2 ω y σ c) ξ θ = _ :=
    ((((hasDerivAt_sq_id ξ).mul sx_x).add (((hasDerivAt_id' ξ).const_mul ω).mul st_x)).sub
      ((c_x.mul ((hasDerivAt_id' ξ).mul yx_x)).add
        ((c_x.mul (((sqD y_x).div_const 2).sub_const 1)).mul y_x))).deriv
  have eEt : pt (E2 ω y σ c) ξ θ = _ :=
    (((sx_t.const_mul (ξ ^ 2)).add (st_t.const_mul (ω * ξ))).sub
      ((c_t.mul (yx_t.const_mul ξ)).add ((c_t.mul (((sqD y_t).div_const 2).sub_const 1)).mul y_t))).deriv
  simp only [LinE2, L]
  rw [eYx, eSx, eSt, eEx, eEt]
  simp only [Phy, Phs, Phc, Xf, E2, L, Pi.mul_apply, Pi.sub_apply, Pi.add_apply, comm2 hy hξ, comm2 hσ hξ]
  field_simp
  ring

theorem lin3_eq {ω : ℝ} {P : ℝ → ℝ} {y c : ℝ → ℝ → ℝ} (hy : C2 y) (hc : C2 c) {ξ θ : ℝ} (hξ : 0 < ξ) :
    LinE3 y c (Phy ω P y) (Phc ω P c) ξ θ =
      (P θ * ξ + 1 / ξ) * ps (E3 y c) ξ θ + P θ * ω * pt (E3 y c) ξ θ +
        (P θ + ω * deriv P θ - 2 / ξ ^ 2) * E3 y c ξ θ := by
  have hξ0 : ξ ≠ 0 := hξ.ne'
  have y_x := hps (by norm_num) hy (θ := θ) hξ
  have y_t := hpt (by norm_num) hy (θ := θ) hξ
  have c_x := hps (by norm_num) hc (θ := θ) hξ
  have c_t := hpt (by norm_num) hc (θ := θ) hξ
  have cx_x := hps one_ne_zero (c1_ps hc) (θ := θ) hξ
  have cx_t := hpt one_ne_zero (c1_ps hc) (θ := θ) hξ
  have ct_x := hps one_ne_zero (c1_pt hc) (θ := θ) hξ
  have eCx : ps (Phc ω P c) ξ θ = _ :=
    (((cx_x.div (hasDerivAt_id' ξ) hξ0).add (c_x.const_mul (P θ + ω * deriv P θ))).add
      ((((hasDerivAt_id' ξ).mul cx_x).add (ct_x.const_mul ω)).const_mul (P θ))).deriv
  have eEx : ps (E3 y c) ξ θ = _ :=
    (((hasDerivAt_id' ξ).mul cx_x).sub ((c_x.mul (sqD y_x)).div_const 2)).deriv
  have eEt : pt (E3 y c) ξ θ = _ :=
    ((cx_t.const_mul ξ).sub ((c_t.mul (sqD y_t)).div_const 2)).deriv
  simp only [LinE3]
  rw [eCx, eEx, eEt]
  simp only [Phy, Phc, Xf, E3, comm2 hc hξ]
  field_simp
  ring

theorem ps_of_zero {g : ℝ → ℝ → ℝ} (h : ∀ ξ θ, 0 < ξ → g ξ θ = 0) {ξ θ : ℝ} (hξ : 0 < ξ) : ps g ξ θ = 0 := by
  have ev : (fun x => g x θ) =ᶠ[𝓝 ξ] (fun _ => (0 : ℝ)) := by
    filter_upwards [lt_mem_nhds hξ] with x hx using h x θ hx
  rw [ps, ev.deriv_eq, deriv_const]

theorem pt_of_zero {g : ℝ → ℝ → ℝ} (h : ∀ ξ θ, 0 < ξ → g ξ θ = 0) {ξ θ : ℝ} (hξ : 0 < ξ) : pt g ξ θ = 0 := by
  rw [pt, show (fun x => g ξ x) = fun _ => (0 : ℝ) from funext fun x => h ξ x hξ, deriv_const]

/-- **Proposition 5 (ii).** If (y, σ, c) is C² on ξ > 0 and solves the inner system there, and P is differentiable at
θ, the mode Φ solves the linearized inner equations at λ = 2 at every (ξ, θ) with ξ > 0. -/
theorem mode2 {ω : ℝ} {P : ℝ → ℝ} {y σ c : ℝ → ℝ → ℝ} (hy : C2 y) (hσ : C2 σ) (hc : C2 c)
    (h : Inner ω y σ c) {ξ θ : ℝ} (hξ : 0 < ξ) (hP : DifferentiableAt ℝ P θ) :
    LinE1 ω 2 σ c (Phy ω P y) (Phs ω P σ) (Phc ω P c) ξ θ = 0 ∧
      LinE2 ω 2 y c (Phy ω P y) (Phs ω P σ) (Phc ω P c) ξ θ = 0 ∧
        LinE3 y c (Phy ω P y) (Phc ω P c) ξ θ = 0 := by
  have h1 : ∀ ξ θ, 0 < ξ → E1 ω y σ c ξ θ = 0 := fun ξ θ hξ => (h ξ θ hξ).1
  have h2 : ∀ ξ θ, 0 < ξ → E2 ω y σ c ξ θ = 0 := fun ξ θ hξ => (h ξ θ hξ).2.1
  have h3 : ∀ ξ θ, 0 < ξ → E3 y c ξ θ = 0 := fun ξ θ hξ => (h ξ θ hξ).2.2
  refine ⟨?_, ?_, ?_⟩
  · rw [lin1_eq hy hσ hc hξ hP, ps_of_zero h1 hξ, pt_of_zero h1 hξ, h1 ξ θ hξ]
    ring
  · rw [lin2_eq hy hσ hc hξ hP, ps_of_zero h2 hξ, pt_of_zero h2 hξ, h2 ξ θ hξ]
    ring
  · rw [lin3_eq hy hc hξ, ps_of_zero h3 hξ, pt_of_zero h3 hξ, h3 ξ θ hξ]
    ring

/-! ## 5. The family -/

/-- η(t) = e^τP(θ) = P(θ(t))/(−t). -/
def eta (ω : ℝ) (P : ℝ → ℝ) (t : ℝ) : ℝ := P (th ω t) / -t

/-- T_ε(t) = t + εη(t). -/
def Teps (ω : ℝ) (P : ℝ → ℝ) (ε t : ℝ) : ℝ := t + ε * eta ω P t

/-- 1/t² = e^{2τ} at t = t(θ). -/
theorem inv_tq_sq (ω θ : ℝ) : 1 / tq ω θ ^ 2 = Real.exp (2 * θ / ω) := by
  rw [tq, neg_sq, ← Real.exp_nat_mul, one_div, ← Real.exp_neg]
  congr 1
  push_cast
  ring

/-- The image under the family of a point (ξ, θ): the field f at (ξ(s + ε, T_ε(t)), θ(T_ε(t))), s = s(ξ, θ),
t = t(θ), has ε-derivative (f_ξ/ξ + P·Xf)/t² at ε = 0. -/
theorem curve {ω : ℝ} (hω : ω ≠ 0) (P : ℝ → ℝ) {f : ℝ → ℝ → ℝ} {ξ θ : ℝ} (hξ : 0 < ξ)
    (hf : DifferentiableAt ℝ (U2 f) (ξ, θ)) :
    HasDerivAt (fun ε => f (xi (sq ω ξ θ + ε) (Teps ω P ε (tq ω θ))) (th ω (Teps ω P ε (tq ω θ))))
      ((ps f ξ θ / ξ + P θ * Xf ω f ξ θ) / tq ω θ ^ 2) 0 := by
  have hs : 0 < sq ω ξ θ := sq_pos ω θ hξ
  have ht : tq ω θ < 0 := tq_neg ω θ
  have hxi : xi (sq ω ξ θ) (tq ω θ) = ξ := xi_sq ω θ hξ
  have hth : th ω (tq ω θ) = θ := th_tq hω θ
  have hrho : rho (sq ω ξ θ) = ξ * -tq ω θ := by
    have e := hxi
    rwa [xi, div_eq_iff (neg_ne_zero.2 ht.ne)] at e
  have hT : HasDerivAt (fun ε => Teps ω P ε (tq ω θ)) (1 * eta ω P (tq ω θ)) 0 :=
    ((hasDerivAt_id' 0).mul_const _).const_add _
  have hr : HasDerivAt (fun ε => rho (sq ω ξ θ + ε)) (1 / rho (sq ω ξ θ) * 1) 0 :=
    (hasDerivAt_rho hs).comp_of_eq 0 ((hasDerivAt_id' 0).const_add _) (add_zero _).symm
  have ha : HasDerivAt (fun ε => xi (sq ω ξ θ + ε) (Teps ω P ε (tq ω θ))) _ 0 :=
    hr.div hT.neg (by rw [Teps, zero_mul, add_zero, neg_ne_zero]; exact ht.ne)
  have hb : HasDerivAt (fun ε => th ω (Teps ω P ε (tq ω θ))) _ 0 :=
    (hasDerivAt_th ω ht).comp_of_eq 0 hT (by rw [Teps, zero_mul, add_zero])
  have hc := hf.hasFDerivAt.comp_hasDerivAt_of_eq 0 (ha.prodMk hb)
    (by simp only [Teps, zero_mul, add_zero, hxi, hth])
  refine hc.congr_deriv ?_
  rw [fderiv_apply hf]
  simp only [Teps, eta, zero_mul, add_zero, hth, hrho, Xf]
  have ht0 : tq ω θ ≠ 0 := ht.ne
  field_simp
  ring

theorem sq_eq (ω ξ θ : ℝ) : sq ω ξ θ = ξ ^ 2 * tq ω θ ^ 2 / 2 := by
  simp only [HeatForm.sq, tq]
  ring

/-- The ε-derivative of y along the family is e^{2τ}Φ_y. -/
theorem fam_y {ω : ℝ} (hω : ω ≠ 0) (P : ℝ → ℝ) {y : ℝ → ℝ → ℝ} {ξ θ : ℝ} (hξ : 0 < ξ)
    (hy : DifferentiableAt ℝ (U2 y) (ξ, θ)) :
    HasDerivAt (fun ε => toY ω (Yr ε (Teps ω P ε) (Yh ω y)) ξ θ) (Phy ω P y ξ θ / tq ω θ ^ 2) 0 := by
  have hs : 0 < sq ω ξ θ := sq_pos ω θ hξ
  have hr0 : √(sq ω ξ θ) ≠ 0 := (Real.sqrt_pos.2 hs).ne'
  have hsq : HasDerivAt (fun ε => √(sq ω ξ θ + ε)) (1 / (2 * √(sq ω ξ θ)) * 1) 0 :=
    (Real.hasDerivAt_sqrt hs.ne').comp_of_eq 0 ((hasDerivAt_id' 0).const_add _) (add_zero _).symm
  have hG := (hasDerivAt_const (0 : ℝ) √(sq ω ξ θ)).div hsq (by rw [add_zero]; exact hr0)
  have e : (fun ε => toY ω (Yr ε (Teps ω P ε) (Yh ω y)) ξ θ) = fun ε =>
      y (xi (sq ω ξ θ + ε) (Teps ω P ε (tq ω θ))) (th ω (Teps ω P ε (tq ω θ))) *
        (√(sq ω ξ θ) / √(sq ω ξ θ + ε)) := by
    funext ε
    simp only [toY, Yr, Yh]
    ring
  rw [e]
  refine ((curve hω P hξ hy).mul hG).congr_deriv ?_
  simp only [Teps, zero_mul, add_zero, xi_sq ω θ hξ, th_tq hω θ, Pi.div_apply, Real.sq_sqrt hs.le,
    div_self hr0]
  have ht0 : tq ω θ ≠ 0 := (tq_neg ω θ).ne
  field_simp
  rw [sq_eq, Phy]
  field_simp
  ring

/-- The ε-derivative of σ along the family is e^{2τ}Φ_σ. -/
theorem fam_s {ω : ℝ} (hω : ω ≠ 0) (P : ℝ → ℝ) {σ : ℝ → ℝ → ℝ} {ξ θ : ℝ} (hξ : 0 < ξ)
    (hσ : DifferentiableAt ℝ (U2 σ) (ξ, θ)) :
    HasDerivAt (fun ε => toS ω (Yr ε (Teps ω P ε) (Sh ω σ)) ξ θ) (Phs ω P σ ξ θ / tq ω θ ^ 2) 0 := by
  have hs : 0 < sq ω ξ θ := sq_pos ω θ hξ
  have hG := (hasDerivAt_const (0 : ℝ) (sq ω ξ θ)).div ((hasDerivAt_id' 0).const_add (sq ω ξ θ))
    (by rw [add_zero]; exact hs.ne')
  have e : (fun ε => toS ω (Yr ε (Teps ω P ε) (Sh ω σ)) ξ θ) = fun ε =>
      σ (xi (sq ω ξ θ + ε) (Teps ω P ε (tq ω θ))) (th ω (Teps ω P ε (tq ω θ))) *
        (sq ω ξ θ / (sq ω ξ θ + ε)) := by
    funext ε
    simp only [toS, Yr, Sh]
    by_cases hB : sq ω ξ θ + ε = 0
    · simp [hB]
    · field_simp
  rw [e]
  refine ((curve hω P hξ hσ).mul hG).congr_deriv ?_
  simp only [Teps, zero_mul, add_zero, xi_sq ω θ hξ, th_tq hω θ, Pi.div_apply, div_self hs.ne']
  have ht0 : tq ω θ ≠ 0 := (tq_neg ω θ).ne
  rw [sq_eq, Phs]
  field_simp
  ring

/-- η′(t) = (P + ωP′)/t² at t = t(θ). -/
theorem hasDerivAt_eta {ω : ℝ} (hω : ω ≠ 0) {P : ℝ → ℝ} {θ : ℝ} (hP : DifferentiableAt ℝ P θ) :
    HasDerivAt (eta ω P) ((P θ + ω * deriv P θ) / tq ω θ ^ 2) (tq ω θ) := by
  have ht := tq_neg ω θ
  have hth : th ω (tq ω θ) = θ := th_tq hω θ
  have hP' : HasDerivAt P (deriv P θ) (th ω (tq ω θ)) := by
    rw [hth]
    exact hP.hasDerivAt
  refine ((hP'.comp (tq ω θ) (hasDerivAt_th ω ht)).div (hasDerivAt_id' _).neg (neg_ne_zero.2 ht.ne)).congr_deriv ?_
  simp only [Function.comp_apply, Pi.neg_apply, hth]
  have ht0 : tq ω θ ≠ 0 := ht.ne
  field_simp
  ring

/-- The ε-derivative of c along the family is e^{2τ}Φ_c; it uses P′(θ). -/
theorem fam_c {ω : ℝ} (hω : ω ≠ 0) {P : ℝ → ℝ} {c : ℝ → ℝ → ℝ} {ξ θ : ℝ} (hξ : 0 < ξ)
    (hc : DifferentiableAt ℝ (U2 c) (ξ, θ)) (hP : DifferentiableAt ℝ P θ) :
    HasDerivAt (fun ε => toC ω (Cr ε (Teps ω P ε) (Ch ω c)) ξ θ) (Phc ω P c ξ θ / tq ω θ ^ 2) 0 := by
  have hTd : ∀ ε, deriv (Teps ω P ε) (tq ω θ) = 1 + ε * ((P θ + ω * deriv P θ) / tq ω θ ^ 2) := fun ε =>
    ((hasDerivAt_id' _).add ((hasDerivAt_eta hω hP).const_mul ε)).deriv
  have e : (fun ε => toC ω (Cr ε (Teps ω P ε) (Ch ω c)) ξ θ) = fun ε =>
      (1 + ε * ((P θ + ω * deriv P θ) / tq ω θ ^ 2)) *
        c (xi (sq ω ξ θ + ε) (Teps ω P ε (tq ω θ))) (th ω (Teps ω P ε (tq ω θ))) := by
    funext ε
    simp only [toC, Cr, Ch]
    rw [hTd ε]
  rw [e]
  refine ((((hasDerivAt_id' 0).mul_const _).const_add 1).mul (curve hω P hξ hc)).congr_deriv ?_
  simp only [Teps, zero_mul, add_zero, xi_sq ω θ hξ, th_tq hω θ]
  have ht0 : tq ω θ ≠ 0 := (tq_neg ω θ).ne
  rw [Phc]
  field_simp
  ring

/-- The family derivatives and the linearized equations together: along T_ε = t + εη the inner fields move by
e^{2τ}Φ, and Φ solves the linearized inner equations at λ = 2. -/
theorem mode2_family {ω : ℝ} (hω : ω ≠ 0) {P : ℝ → ℝ} {y σ c : ℝ → ℝ → ℝ} (hy : C2 y) (hσ : C2 σ) (hc : C2 c)
    (h : Inner ω y σ c) {ξ θ : ℝ} (hξ : 0 < ξ) (hP : DifferentiableAt ℝ P θ) :
    HasDerivAt (fun ε => toY ω (Yr ε (Teps ω P ε) (Yh ω y)) ξ θ) (Real.exp (2 * θ / ω) * Phy ω P y ξ θ) 0 ∧
      HasDerivAt (fun ε => toS ω (Yr ε (Teps ω P ε) (Sh ω σ)) ξ θ) (Real.exp (2 * θ / ω) * Phs ω P σ ξ θ) 0 ∧
        HasDerivAt (fun ε => toC ω (Cr ε (Teps ω P ε) (Ch ω c)) ξ θ)
          (Real.exp (2 * θ / ω) * Phc ω P c ξ θ) 0 ∧
          LinE1 ω 2 σ c (Phy ω P y) (Phs ω P σ) (Phc ω P c) ξ θ = 0 ∧
            LinE2 ω 2 y c (Phy ω P y) (Phs ω P σ) (Phc ω P c) ξ θ = 0 ∧
              LinE3 y c (Phy ω P y) (Phc ω P c) ξ θ = 0 := by
  have e : ∀ a : ℝ, a / tq ω θ ^ 2 = Real.exp (2 * θ / ω) * a := fun a => by
    rw [← inv_tq_sq, div_eq_mul_one_div, mul_comm]
  have d : ∀ {f : ℝ → ℝ → ℝ}, C2 f → DifferentiableAt ℝ (U2 f) (ξ, θ) := fun hf =>
    (cdAt hf hξ).differentiableAt (by norm_num)
  refine ⟨?_, ?_, ?_, mode2 hy hσ hc h hξ hP⟩
  · rw [← e]
    exact fam_y hω P hξ (d hy)
  · rw [← e]
    exact fam_s hω P hξ (d hσ)
  · rw [← e]
    exact fam_c hω hξ (d hc) hP

/-! ## 6. The linearization -/

/-- (f + εe^{λτ}u)(ξ, θ), τ = θ/ω. -/
def pert (ω l ε : ℝ) (f u : ℝ → ℝ → ℝ) (ξ θ : ℝ) : ℝ := f ξ θ + ε * (Real.exp (l * θ / ω) * u ξ θ)

theorem lps {f : ℝ → ℝ → ℝ} {ξ θ : ℝ} (h : DifferentiableAt ℝ (U2 f) (ξ, θ)) :
    HasDerivAt (fun x => f x θ) (ps f ξ θ) ξ := by
  have d := line_s h
  rw [show ps f ξ θ = fderiv ℝ (U2 f) (ξ, θ) (1, 0) from d.deriv]
  exact d

theorem lpt {f : ℝ → ℝ → ℝ} {ξ θ : ℝ} (h : DifferentiableAt ℝ (U2 f) (ξ, θ)) :
    HasDerivAt (fun x => f ξ x) (pt f ξ θ) θ := by
  have d := line_t h
  rw [show pt f ξ θ = fderiv ℝ (U2 f) (ξ, θ) (0, 1) from d.deriv]
  exact d

theorem hasDerivAt_expl (ω l θ : ℝ) :
    HasDerivAt (fun x => Real.exp (l * x / ω)) (Real.exp (l * θ / ω) * (l / ω)) θ :=
  ((((hasDerivAt_id' θ).const_mul l).div_const ω).exp).congr_deriv (by ring)

theorem ps_pert {ω l ε : ℝ} {f u : ℝ → ℝ → ℝ} {ξ θ : ℝ} (hf : DifferentiableAt ℝ (U2 f) (ξ, θ))
    (hu : DifferentiableAt ℝ (U2 u) (ξ, θ)) :
    ps (pert ω l ε f u) ξ θ = ps f ξ θ + ε * (Real.exp (l * θ / ω) * ps u ξ θ) :=
  ((lps hf).add (((lps hu).const_mul (Real.exp (l * θ / ω))).const_mul ε)).deriv

theorem pt_pert {ω l ε : ℝ} {f u : ℝ → ℝ → ℝ} {ξ θ : ℝ} (hf : DifferentiableAt ℝ (U2 f) (ξ, θ))
    (hu : DifferentiableAt ℝ (U2 u) (ξ, θ)) :
    pt (pert ω l ε f u) ξ θ = pt f ξ θ + ε * (Real.exp (l * θ / ω) * (l / ω * u ξ θ + pt u ξ θ)) := by
  have h := (lpt hf).add (((hasDerivAt_expl ω l θ).mul (lpt hu)).const_mul ε)
  rw [show pt (pert ω l ε f u) ξ θ = deriv (fun x => f ξ x + ε * (Real.exp (l * x / ω) * u ξ x)) θ from rfl]
  exact (h.congr_deriv (by ring)).deriv

theorem aff (a b : ℝ) : HasDerivAt (fun ε : ℝ => a + ε * b) b 0 := by
  simpa using ((hasDerivAt_id' (0 : ℝ)).mul_const b).const_add a

/-- LinE1 is the linearization of E1: e^{λτ}LinE1 is the ε-derivative at 0 of E1 at (y, σ, c) + εe^{λτ}(u, v, w). -/
theorem lin_E1 {ω l : ℝ} (hω : ω ≠ 0) {y σ c u v w : ℝ → ℝ → ℝ} {ξ θ : ℝ}
    (hy : DifferentiableAt ℝ (U2 y) (ξ, θ)) (hu : DifferentiableAt ℝ (U2 u) (ξ, θ)) :
    HasDerivAt (fun ε => E1 ω (pert ω l ε y u) (pert ω l ε σ v) (pert ω l ε c w) ξ θ)
      (Real.exp (l * θ / ω) * LinE1 ω l σ c u v w ξ θ) 0 := by
  have hf : (fun ε => E1 ω (pert ω l ε y u) (pert ω l ε σ v) (pert ω l ε c w) ξ θ) = fun ε =>
      ξ ^ 2 * (ps y ξ θ + ε * (Real.exp (l * θ / ω) * ps u ξ θ)) +
        ω * ξ * (pt y ξ θ + ε * (Real.exp (l * θ / ω) * (l / ω * u ξ θ + pt u ξ θ))) -
        (c ξ θ + ε * (Real.exp (l * θ / ω) * w ξ θ)) * (σ ξ θ + ε * (Real.exp (l * θ / ω) * v ξ θ)) := by
    funext ε
    simp only [E1, L, ps_pert hy hu, pt_pert hy hu, pert]
  rw [hf]
  refine ((((aff _ _).const_mul _).add ((aff _ _).const_mul _)).sub ((aff _ _).mul (aff _ _))).congr_deriv ?_
  simp only [LinE1, L, zero_mul, add_zero]
  field_simp
  ring

/-- LinE2 is the linearization of E2. -/
theorem lin_E2 {ω l : ℝ} (hω : ω ≠ 0) {y σ c u v w : ℝ → ℝ → ℝ} {ξ θ : ℝ}
    (hy : DifferentiableAt ℝ (U2 y) (ξ, θ)) (hσ : DifferentiableAt ℝ (U2 σ) (ξ, θ))
    (hu : DifferentiableAt ℝ (U2 u) (ξ, θ)) (hv : DifferentiableAt ℝ (U2 v) (ξ, θ)) :
    HasDerivAt (fun ε => E2 ω (pert ω l ε y u) (pert ω l ε σ v) (pert ω l ε c w) ξ θ)
      (Real.exp (l * θ / ω) * LinE2 ω l y c u v w ξ θ) 0 := by
  have hf : (fun ε => E2 ω (pert ω l ε y u) (pert ω l ε σ v) (pert ω l ε c w) ξ θ) = fun ε =>
      ξ ^ 2 * (ps σ ξ θ + ε * (Real.exp (l * θ / ω) * ps v ξ θ)) +
        ω * ξ * (pt σ ξ θ + ε * (Real.exp (l * θ / ω) * (l / ω * v ξ θ + pt v ξ θ))) -
        ((c ξ θ + ε * (Real.exp (l * θ / ω) * w ξ θ)) * (ξ * (ps y ξ θ + ε * (Real.exp (l * θ / ω) * ps u ξ θ))) +
          (c ξ θ + ε * (Real.exp (l * θ / ω) * w ξ θ)) *
            ((y ξ θ + ε * (Real.exp (l * θ / ω) * u ξ θ)) * (y ξ θ + ε * (Real.exp (l * θ / ω) * u ξ θ)) / 2 - 1) *
            (y ξ θ + ε * (Real.exp (l * θ / ω) * u ξ θ))) := by
    funext ε
    simp only [E2, L, ps_pert hσ hv, pt_pert hσ hv, ps_pert hy hu, pert]
    ring
  rw [hf]
  refine ((((aff _ _).const_mul _).add ((aff _ _).const_mul _)).sub (((aff _ _).mul ((aff _ _).const_mul _)).add
    (((aff _ _).mul ((((aff _ _).mul (aff _ _)).div_const 2).sub_const 1)).mul (aff _ _)))).congr_deriv ?_
  simp only [LinE2, L, Pi.mul_apply, zero_mul, add_zero]
  field_simp
  ring

/-- LinE3 is the linearization of E3. -/
theorem lin_E3 {ω l : ℝ} {y c u w : ℝ → ℝ → ℝ} {ξ θ : ℝ} (hc : DifferentiableAt ℝ (U2 c) (ξ, θ))
    (hw : DifferentiableAt ℝ (U2 w) (ξ, θ)) :
    HasDerivAt (fun ε => E3 (pert ω l ε y u) (pert ω l ε c w) ξ θ)
      (Real.exp (l * θ / ω) * LinE3 y c u w ξ θ) 0 := by
  have hf : (fun ε => E3 (pert ω l ε y u) (pert ω l ε c w) ξ θ) = fun ε =>
      ξ * (ps c ξ θ + ε * (Real.exp (l * θ / ω) * ps w ξ θ)) -
        (c ξ θ + ε * (Real.exp (l * θ / ω) * w ξ θ)) *
          ((y ξ θ + ε * (Real.exp (l * θ / ω) * u ξ θ)) * (y ξ θ + ε * (Real.exp (l * θ / ω) * u ξ θ))) / 2 := by
    funext ε
    simp only [E3, ps_pert hc hw, pert]
    ring
  rw [hf]
  refine (((aff _ _).const_mul _).sub (((aff _ _).mul ((aff _ _).mul (aff _ _))).div_const 2)).congr_deriv ?_
  simp only [LinE3, Pi.mul_apply, zero_mul, add_zero]
  ring

/-! ## 7. Controls: false statements proved false -/

/-- With λ = 1 in place of 2 the mode fails: on the exact solution y = √2, σ = 0, c = ξ with P = 0, LinE1 at λ = 1
is √2/ξ. -/
theorem control_lambda_one :
    ¬ ∀ (ω : ℝ) (P : ℝ → ℝ) (y σ c : ℝ → ℝ → ℝ), C2 y → C2 σ → C2 c → Inner ω y σ c → ∀ ξ θ, 0 < ξ →
      DifferentiableAt ℝ P θ → LinE1 ω 1 σ c (Phy ω P y) (Phs ω P σ) (Phc ω P c) ξ θ = 0 := by
  intro h
  have cy : C2 (fun _ _ => √2) := contDiffOn_const
  have cs : C2 (fun _ _ => (0 : ℝ)) := contDiffOn_const
  have cc : C2 (fun ξ _ => ξ) := contDiff_fst.contDiffOn
  have hin : Inner 1 (fun _ _ => √2) (fun _ _ => 0) (fun ξ _ => ξ) := by
    intro ξ θ _
    simp [E1, E2, E3, L, ps, pt]
  have h1 := h 1 (fun _ => 0) _ _ _ cy cs cc hin 1 0 one_pos (differentiableAt_const _)
  have hu : Phy 1 (fun _ => 0) (fun _ _ => √2) = fun x _ => -√2 / x ^ 2 := by
    funext x θ
    simp [Phy, ps]
  have hv : Phs 1 (fun _ => 0) (fun _ _ => 0) = fun _ _ => 0 := by
    funext x θ
    simp [Phs, ps]
  have hD : HasDerivAt (fun x : ℝ => -√2 / x ^ 2) (2 * √2) 1 := by
    have := (hasDerivAt_const (1 : ℝ) (-√2)).div (hasDerivAt_pow 2 (1 : ℝ)) (by norm_num)
    convert this using 1
    norm_num
    ring
  rw [hu, hv] at h1
  simp only [LinE1, L, ps, pt, hD.deriv, deriv_const] at h1
  norm_num at h1
  have : 0 < √2 := by positivity
  linarith

/-- Φ_c without its ωP′c term breaks `lin1_eq`: LinE1 moves by ωP′cσ, which is 1 at ω = 1, P = id, c = σ = 1. -/
theorem control_no_eta_prime :
    ¬ ∀ (ω : ℝ) (P : ℝ → ℝ) (y σ c : ℝ → ℝ → ℝ), C2 y → C2 σ → C2 c → ∀ ξ θ, 0 < ξ →
      DifferentiableAt ℝ P θ →
      LinE1 ω 2 σ c (Phy ω P y) (Phs ω P σ) (fun ξ θ => ps c ξ θ / ξ + P θ * c ξ θ + P θ * Xf ω c ξ θ) ξ θ =
        (P θ * ξ + 1 / ξ) * ps (E1 ω y σ c) ξ θ + P θ * ω * pt (E1 ω y σ c) ξ θ +
          (P θ + ω * deriv P θ - 2 / ξ ^ 2) * E1 ω y σ c ξ θ := by
  intro h
  have c1 : C2 (fun _ _ => (1 : ℝ)) := contDiffOn_const
  have c0 : C2 (fun _ _ => (0 : ℝ)) := contDiffOn_const
  have hd : DifferentiableAt ℝ (fun x : ℝ => x) 1 := differentiableAt_id
  have h1 := h 1 (fun x => x) (fun _ _ => 0) (fun _ _ => 1) (fun _ _ => 1) c0 c1 c1 1 1 one_pos hd
  have h2 := lin1_eq (ω := 1) (P := fun x => x) (θ := 1) c0 c1 c1 one_pos hd
  have e := h1.trans h2.symm
  simp only [LinE1, Phc, deriv_id''] at e
  linarith

/-- Φ_σ with ξσ_ξ − σ in place of ξσ_ξ − 2σ breaks `lin1_eq`: LinE1 moves by −cσ/ξ². -/
theorem control_sigma_weight :
    ¬ ∀ (ω : ℝ) (P : ℝ → ℝ) (y σ c : ℝ → ℝ → ℝ), C2 y → C2 σ → C2 c → ∀ ξ θ, 0 < ξ →
      DifferentiableAt ℝ P θ →
      LinE1 ω 2 σ c (Phy ω P y) (fun ξ θ => (ξ * ps σ ξ θ - σ ξ θ) / ξ ^ 2 + P θ * Xf ω σ ξ θ) (Phc ω P c) ξ θ =
        (P θ * ξ + 1 / ξ) * ps (E1 ω y σ c) ξ θ + P θ * ω * pt (E1 ω y σ c) ξ θ +
          (P θ + ω * deriv P θ - 2 / ξ ^ 2) * E1 ω y σ c ξ θ := by
  intro h
  have c1 : C2 (fun _ _ => (1 : ℝ)) := contDiffOn_const
  have c0 : C2 (fun _ _ => (0 : ℝ)) := contDiffOn_const
  have hd : DifferentiableAt ℝ (fun _ : ℝ => (0 : ℝ)) 0 := differentiableAt_const _
  have h1 := h 1 (fun _ => 0) (fun _ _ => 0) (fun _ _ => 1) (fun _ _ => 1) c0 c1 c1 1 0 one_pos hd
  have h2 := lin1_eq (ω := 1) (P := fun _ => 0) (θ := 0) c0 c1 c1 one_pos hd
  have e := h1.trans h2.symm
  simp only [LinE1, Phs] at e
  norm_num at e

/-- `lin2_eq` with m₂ = 2 in place of 3 is false: the two sides differ by E2/ξ², which is 1 at ξ = 1 for y = 0,
σ = ξ. -/
theorem control_m2 :
    ¬ ∀ (ω : ℝ) (P : ℝ → ℝ) (y σ c : ℝ → ℝ → ℝ), C2 y → C2 σ → C2 c → ∀ ξ θ, 0 < ξ →
      DifferentiableAt ℝ P θ →
      LinE2 ω 2 y c (Phy ω P y) (Phs ω P σ) (Phc ω P c) ξ θ =
        (P θ * ξ + 1 / ξ) * ps (E2 ω y σ c) ξ θ + P θ * ω * pt (E2 ω y σ c) ξ θ +
          (P θ + ω * deriv P θ - 2 / ξ ^ 2) * E2 ω y σ c ξ θ := by
  intro h
  have c0 : C2 (fun _ _ => (0 : ℝ)) := contDiffOn_const
  have cs : C2 (fun ξ _ => ξ) := contDiff_fst.contDiffOn
  have hd : DifferentiableAt ℝ (fun _ : ℝ => (0 : ℝ)) 0 := differentiableAt_const _
  have h1 := h 1 (fun _ => 0) (fun _ _ => 0) (fun ξ _ => ξ) (fun _ _ => 0) c0 cs c0 1 0 one_pos hd
  have h2 := lin2_eq (ω := 1) (P := fun _ => 0) (θ := 0) c0 cs c0 one_pos hd
  have e := h1.symm.trans h2
  have hE : E2 1 (fun _ _ => 0) (fun ξ _ => ξ) (fun _ _ => 0) 1 0 = 1 := by
    simp [E2, L, ps, pt]
  rw [hE] at e
  norm_num at e

theorem minus_eta (ω ε : ℝ) (P : ℝ → ℝ) (t : ℝ) : t - ε * eta ω P t = Teps ω (fun θ => -P θ) ε t := by
  simp only [Teps, eta]
  ring

/-- With T_ε(t) = t − εη(t) the ε-derivative of y is e^{2τ} times (ξy_ξ − y)/ξ² − P·Xy, not Φ_y: false at
y = ξ, P = 1, ω = 1, (ξ, θ) = (1, 0), where Xy = 1. -/
theorem control_minus_eta :
    ¬ ∀ (ω : ℝ) (P : ℝ → ℝ) (y : ℝ → ℝ → ℝ) (ξ θ : ℝ), ω ≠ 0 → 0 < ξ → DifferentiableAt ℝ (U2 y) (ξ, θ) →
      HasDerivAt (fun ε => toY ω (Yr ε (fun t => t - ε * eta ω P t) (Yh ω y)) ξ θ)
        (Phy ω P y ξ θ / tq ω θ ^ 2) 0 := by
  intro h
  have hd : DifferentiableAt ℝ (U2 fun x _ => x) ((1 : ℝ), (0 : ℝ)) := differentiableAt_fst
  have h1 := h 1 (fun _ => 1) (fun x _ => x) 1 0 one_ne_zero one_pos hd
  simp only [minus_eta] at h1
  have e := h1.unique (fam_y one_ne_zero (fun _ => -1) one_pos hd)
  rw [div_left_inj' (pow_ne_zero 2 (tq_neg 1 0).ne)] at e
  simp only [Phy, Xf, ps, pt, deriv_id'', deriv_const] at e
  norm_num at e

end

end DSS.Lambda2Linear
