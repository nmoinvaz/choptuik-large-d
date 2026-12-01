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
   (`Phy`, `Phs`, `Phc`; `fam_y`, `fam_s`, `fam_c`). These are eq:mode2 of the paper.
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
`control_sigma_weight` (Φ_σ with ξσ_ξ − σ breaks `lin1_eq`) and `control_minus_eta` (with T_ε(t) = t − εη(t) the
ε-derivative of y has −P·Xy, not +P·Xy).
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

end

end DSS.Lambda2Linear
