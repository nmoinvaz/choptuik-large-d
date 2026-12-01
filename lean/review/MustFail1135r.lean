import DSS

/-!
#1135: 49 mutated statements under the proof scripts of the true ones in `DSS/Lambda2Linear.lean` (row 10 (c) of
proof/FORMAL.md, Proposition 5 (i)–(ii) of the math paper: the heat symmetries, the family t + εη, the linearized
inner equations and the λ = 2 mode; the controls are not copied). This file must NOT compile. From `lean/`:

    lake env lean review/MustFail1135r.lean      -- exit 1, with 51 errors (a script can fail at several steps)

It shows that those proof scripts do not close a false goal. Each mutated statement is false at the point its
docstring names. Made by the scratch script `mkmustfail1135r.py`, which copies each true theorem and
changes only its statement.
-/

namespace DSS.Lambda2Linear

open DSS.L2Operator (ps pt)
open DSS.L2Forcing (U2 line_s line_t near_s near_t)
open DSS.HeatForm
open Real Set Filter Topology

noncomputable section

/-- no factor T′: false at T(t) = 2t, Y = t, ε = 0, where the sides are 2 and 1. -/
theorem wrong_pt_Yr {ε : ℝ} {T : ℝ → ℝ} {Y : ℝ → ℝ → ℝ} {s t : ℝ} (hT : DifferentiableAt ℝ T t)
    (hY : DifferentiableAt ℝ (fun x => Y (s + ε) x) (T t)) :
    pt (Yr ε T Y) s t = pt Y (s + ε) (T t) := by
  have h := hY.hasDerivAt.comp t hT.hasDerivAt
  rw [pt, show (fun x => Yr ε T Y s x) = (fun x => Y (s + ε) x) ∘ T from rfl, h.deriv, mul_comm]
  rfl

/-- s in place of s + ε: false at ε = 1, T = id, Y = s², s = 0, where the sides are 2 and 0. -/
theorem wrong_ps_Yr (ε : ℝ) (T : ℝ → ℝ) (Y : ℝ → ℝ → ℝ) (s t : ℝ) : ps (Yr ε T Y) s t = ps Y s (T t) :=
  deriv_comp_add_const (f := fun x => Y x (T t)) ε s

/-- no factor T′: false at T(t) = 2t, C = s, ε = 0, where the sides are 2 and 1. -/
theorem wrong_ps_Cr (ε : ℝ) (T : ℝ → ℝ) (C : ℝ → ℝ → ℝ) (s t : ℝ) :
    ps (Cr ε T C) s t = ps C (s + ε) (T t) := by
  show deriv (fun x => deriv T t * C (x + ε) (T t)) s = _
  rw [deriv_const_mul_field']
  exact congrArg _ (deriv_comp_add_const (f := fun x => C x (T t)) ε s)

/-- no factor T′: false at T(t) = 2t, Y = t, S = C = 0, ε = 0, where the sides are 2 and 1. -/
theorem wrong_A1_reparam {ε : ℝ} {T : ℝ → ℝ} {Y S C : ℝ → ℝ → ℝ} {s t : ℝ} (hT : DifferentiableAt ℝ T t)
    (hY : DifferentiableAt ℝ (fun x => Y (s + ε) x) (T t)) :
    A1 (Yr ε T Y) (Yr ε T S) (Cr ε T C) s t = A1 Y S C (s + ε) (T t) := by
  rw [A1, A1, pt_Yr hT hY, Yr, Cr]
  ring

/-- no factor T′: false at T(t) = 2t, S = t, Y = C = 0, ε = 0, where the sides are 2 and 1. -/
theorem wrong_A2_reparam {ε : ℝ} {T : ℝ → ℝ} {Y S C : ℝ → ℝ → ℝ} {s t : ℝ} (hT : DifferentiableAt ℝ T t)
    (hS : DifferentiableAt ℝ (fun x => S (s + ε) x) (T t)) :
    A2 (Yr ε T Y) (Yr ε T S) (Cr ε T C) s t = A2 Y S C (s + ε) (T t) := by
  rw [A2, A2, pt_Yr hT hS, ps_Yr, Yr, Cr]
  ring

/-- no factor T′: false at T(t) = 2t, C = s, Y = 0, ε = 0, where the sides are 2 and 1. -/
theorem wrong_A3_reparam (ε : ℝ) (T : ℝ → ℝ) (Y C : ℝ → ℝ → ℝ) (s t : ℝ) :
    A3 (Yr ε T Y) (Cr ε T C) s t = A3 Y C (s + ε) (T t) := by
  rw [A3, A3, ps_Cr, Yr, Cr]
  ring

/-- the first old residual at s in place of s + ε: false at ε = 1, T = id, Y = st, S = C = 0, s = 0, where the new Y_t
is 1. -/
theorem wrong_heat_reparam {ε : ℝ} {T : ℝ → ℝ} {Y S C : ℝ → ℝ → ℝ} {s t : ℝ} (hT : DifferentiableAt ℝ T t)
    (hY : DifferentiableAt ℝ (fun x => Y (s + ε) x) (T t)) (hS : DifferentiableAt ℝ (fun x => S (s + ε) x) (T t))
    (h : A1 Y S C s (T t) = 0 ∧ A2 Y S C (s + ε) (T t) = 0 ∧ A3 Y C (s + ε) (T t) = 0) :
    A1 (Yr ε T Y) (Yr ε T S) (Cr ε T C) s t = 0 ∧ A2 (Yr ε T Y) (Yr ε T S) (Cr ε T C) s t = 0 ∧
      A3 (Yr ε T Y) (Cr ε T C) s t = 0 := by
  rw [A1_reparam hT hY, A2_reparam hT hS, A3_reparam, h.1, h.2.1, h.2.2]
  simp

/-- the s-line in place of the joint derivative: false at F = |t|, (s, t) = (0, 0). -/
theorem wrong_diff_line_t {F : ℝ → ℝ → ℝ} {s t : ℝ} (h : DifferentiableAt ℝ (fun x => F x t) s) :
    DifferentiableAt ℝ (fun x => F s x) t :=
  (line_t h).differentiableAt

/-- the t-line in place of the joint derivative: false at F = |s|, (s, t) = (0, 0). -/
theorem wrong_diff_line_s {F : ℝ → ℝ → ℝ} {s t : ℝ} (h : DifferentiableAt ℝ (fun x => F s x) t) :
    DifferentiableAt ℝ (fun x => F x t) s :=
  (line_s h).differentiableAt

/-- −1 ≤ ε in place of 0 ≤ ε: false at ε = −1, T = id, S = C = 0, Y = t for s ≤ 0 and 0 for s > 0, at (s, t) = (1/2,
−1), where the new Y_t is 1. -/
theorem wrong_Heat_reparam {ε : ℝ} (hε : -1 ≤ ε) {T : ℝ → ℝ} (hT : ∀ t < 0, DifferentiableAt ℝ T t)
    (hTneg : ∀ t < 0, T t < 0) {Y S C : ℝ → ℝ → ℝ} (hY : DiffQ Y) (hS : DiffQ S) (h : Heat Y S C) :
    Heat (Yr ε T Y) (Yr ε T S) (Cr ε T C) := by
  intro s t hs ht
  have hs' : 0 < s + ε := by linarith
  exact heat_reparam (hT t ht) (diff_line_t (hY _ _ hs' (hTneg t ht))) (diff_line_t (hS _ _ hs' (hTneg t ht)))
    (h _ _ hs' (hTneg t ht))

/-- ·a in place of /a: false at a = 2, F = t, (s, t) = (0, 0), where the sides are 1/2 and 2. -/
theorem wrong_pt_scale {a : ℝ} {F : ℝ → ℝ → ℝ} {s t : ℝ} (hF : DifferentiableAt ℝ (fun x => F (s / a ^ 2) x) (t / a)) :
    deriv (fun x => F (s / a ^ 2) (x / a)) t = pt F (s / a ^ 2) (t / a) * a := by
  have h := hF.hasDerivAt.comp t ((hasDerivAt_id' t).div_const a)
  rw [show (fun x => F (s / a ^ 2) (x / a)) = (fun x => F (s / a ^ 2) x) ∘ (fun x => x / a) from rfl, h.deriv]
  simp only [pt]
  ring

/-- /a in place of /a²: false at a = 2, F = s, (s, t) = (0, 0), where the sides are 1/4 and 1/2. -/
theorem wrong_ps_scale {a : ℝ} {F : ℝ → ℝ → ℝ} {s t : ℝ} (hF : DifferentiableAt ℝ (fun x => F x (t / a)) (s / a ^ 2)) :
    deriv (fun x => F (x / a ^ 2) (t / a)) s = ps F (s / a ^ 2) (t / a) / a := by
  have h := hF.hasDerivAt.comp s ((hasDerivAt_id' s).div_const (a ^ 2))
  rw [show (fun x => F (x / a ^ 2) (t / a)) = (fun x => F x (t / a)) ∘ (fun x => x / a ^ 2) from rfl, h.deriv]
  simp only [ps]
  ring

/-- a⁻¹ in place of a⁻²: false at a = 2, Y = t, S = C = 0, where the sides are 1/4 and 1/2. -/
theorem wrong_A1_scale {a : ℝ} (ha : a ≠ 0) {Y S C : ℝ → ℝ → ℝ} {s t : ℝ}
    (hY : DifferentiableAt ℝ (fun x => Y (s / a ^ 2) x) (t / a)) :
    A1 (Ya a Y) (Sa a S) (Ca a C) s t = A1 Y S C (s / a ^ 2) (t / a) / a := by
  have e : pt (Ya a Y) s t = deriv (fun x => Y (s / a ^ 2) (x / a)) t / a := by
    show deriv (fun x => Y (s / a ^ 2) (x / a) / a) t = _
    rw [deriv_div_const]
  rw [A1, A1, e, pt_scale hY, Sa, Ca]
  field_simp

/-- a⁻² in place of a⁻³: false at a = 2, S = t, Y = C = 0, where the sides are 1/8 and 1/4. -/
theorem wrong_A2_scale {a : ℝ} (ha : a ≠ 0) {Y S C : ℝ → ℝ → ℝ} {s t : ℝ}
    (hS : DifferentiableAt ℝ (fun x => S (s / a ^ 2) x) (t / a))
    (hY : DifferentiableAt ℝ (fun x => Y x (t / a)) (s / a ^ 2)) :
    A2 (Ya a Y) (Sa a S) (Ca a C) s t = A2 Y S C (s / a ^ 2) (t / a) / a ^ 2 := by
  have e1 : pt (Sa a S) s t = deriv (fun x => S (s / a ^ 2) (x / a)) t / a ^ 2 := by
    show deriv (fun x => S (s / a ^ 2) (x / a) / a ^ 2) t = _
    rw [deriv_div_const]
  have e2 : ps (Ya a Y) s t = deriv (fun x => Y (x / a ^ 2) (t / a)) s / a := by
    show deriv (fun x => Y (x / a ^ 2) (t / a) / a) s = _
    rw [deriv_div_const]
  rw [A2, A2, e1, e2, pt_scale hS, ps_scale hY, Ya, Ca]
  field_simp

/-- a⁻¹ in place of a⁻²: false at a = 2, C = s, Y = 0, where the sides are 1/4 and 1/2. -/
theorem wrong_A3_scale {a : ℝ} (ha : a ≠ 0) {Y C : ℝ → ℝ → ℝ} {s t : ℝ}
    (hC : DifferentiableAt ℝ (fun x => C x (t / a)) (s / a ^ 2)) :
    A3 (Ya a Y) (Ca a C) s t = A3 Y C (s / a ^ 2) (t / a) / a := by
  have e : ps (Ca a C) s t = deriv (fun x => C (x / a ^ 2) (t / a)) s := rfl
  rw [A3, A3, e, ps_scale hC, Ya, Ca]
  field_simp

/-- a ≠ 0 in place of 0 < a: false at a = −1, Y = max(t, 0), S = C = 0, where the new Y_t is 1 on the quadrant. -/
theorem wrong_Heat_scale {a : ℝ} (ha : a ≠ 0) {Y S C : ℝ → ℝ → ℝ} (hY : DiffQ Y) (hS : DiffQ S) (hC : DiffQ C)
    (h : Heat Y S C) : Heat (Ya a Y) (Sa a S) (Ca a C) := by
  intro s t hs ht
  have hs' : 0 < s / a ^ 2 := by positivity
  have ht' : t / a < 0 := div_neg_of_neg_of_pos ht ha
  obtain ⟨h1, h2, h3⟩ := h _ _ hs' ht'
  rw [A1_scale ha.ne' (diff_line_t (hY _ _ hs' ht')),
    A2_scale ha.ne' (diff_line_t (hS _ _ hs' ht')) (diff_line_s (hY _ _ hs' ht')),
    A3_scale ha.ne' (diff_line_s (hC _ _ hs' ht')), h1, h2, h3]
  simp

/-- closed in place of open: false, since (0, 0) is in the closure of ξ > 0. -/
theorem wrong_isOpen_H : IsClosed H := isOpen_lt continuous_const continuous_fst

/-- 0 ≤ ξ in place of 0 < ξ: false at n = 1, f = |ξ|, (ξ, θ) = (0, 0). -/
theorem wrong_cdAt {n : WithTop ℕ∞} {f : ℝ → ℝ → ℝ} (hf : ContDiffOn ℝ n (U2 f) H) {ξ θ : ℝ} (hξ : 0 ≤ ξ) :
    ContDiffAt ℝ n (U2 f) (ξ, θ) :=
  hf.contDiffAt (isOpen_H.mem_nhds hξ)

/-- n ≠ 1 in place of n ≠ 0: false at n = 0, f = |ξ − 1|, (ξ, θ) = (1, 0), where f is not differentiable. -/
theorem wrong_hps {n : WithTop ℕ∞} (hn : n ≠ 1) {f : ℝ → ℝ → ℝ} (hf : ContDiffOn ℝ n (U2 f) H) {ξ θ : ℝ}
    (hξ : 0 < ξ) : HasDerivAt (fun x => f x θ) (ps f ξ θ) ξ := by
  have d := line_s ((cdAt hf (θ := θ) hξ).differentiableAt hn)
  rw [show ps f ξ θ = fderiv ℝ (U2 f) (ξ, θ) (1, 0) from d.deriv]
  exact d

/-- f_ξ in place of f_θ: false at n = 1, f = θ, where f_ξ = 0. -/
theorem wrong_hpt {n : WithTop ℕ∞} (hn : n ≠ 0) {f : ℝ → ℝ → ℝ} (hf : ContDiffOn ℝ n (U2 f) H) {ξ θ : ℝ}
    (hξ : 0 < ξ) : HasDerivAt (fun x => f ξ x) (ps f ξ θ) θ := by
  have d := line_t ((cdAt hf (θ := θ) hξ).differentiableAt hn)
  rw [show pt f ξ θ = fderiv ℝ (U2 f) (ξ, θ) (0, 1) from d.deriv]
  exact d

/-- C² in place of C¹: false at f = |ξ − 1|³, whose f_ξ = 3(ξ − 1)|ξ − 1| is not C² at ξ = 1. -/
theorem wrong_c1_ps {f : ℝ → ℝ → ℝ} (hf : C2 f) : ContDiffOn ℝ 2 (U2 (ps f)) H := by
  have hd : ContDiffOn ℝ 1 (fun p => fderiv ℝ (U2 f) p ((1 : ℝ), (0 : ℝ))) H :=
    (hf.fderiv_of_isOpen isOpen_H (by norm_num)).clm_apply contDiffOn_const
  refine hd.congr fun p hp => ?_
  exact (line_s ((cdAt hf (ξ := p.1) (θ := p.2) hp).differentiableAt (by norm_num))).deriv

/-- C² in place of C¹: false at f = |θ|³, whose f_θ = 3θ|θ| is not C² at θ = 0. -/
theorem wrong_c1_pt {f : ℝ → ℝ → ℝ} (hf : C2 f) : ContDiffOn ℝ 2 (U2 (pt f)) H := by
  have hd : ContDiffOn ℝ 1 (fun p => fderiv ℝ (U2 f) p ((0 : ℝ), (1 : ℝ))) H :=
    (hf.fderiv_of_isOpen isOpen_H (by norm_num)).clm_apply contDiffOn_const
  refine hd.congr fun p hp => ?_
  exact (line_t ((cdAt hf (ξ := p.1) (θ := p.2) hp).differentiableAt (by norm_num))).deriv

/-- f_ξξ in place of f_ξθ: false at f = ξθ, (ξ, θ) = (1, 0), where the sides are 1 and 0. -/
theorem wrong_comm2 {f : ℝ → ℝ → ℝ} (hf : C2 f) {ξ θ : ℝ} (hξ : 0 < ξ) : ps (pt f) ξ θ = ps (ps f) ξ θ := by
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

/-- x in place of 2x: false at x = 1. -/
theorem wrong_hasDerivAt_sq_id (x : ℝ) : HasDerivAt (fun x : ℝ => x ^ 2) x x := by
  simpa using hasDerivAt_pow 2 x

/-- no factor 2: false at f = id, f′ = 1, x = 1. -/
theorem wrong_sqD {f : ℝ → ℝ} {f' x : ℝ} (h : HasDerivAt f f' x) : HasDerivAt (fun x => f x ^ 2) (f x * f') x := by
  simpa using h.fun_pow 2

/-- m₁ = 3 in place of 2: false at y = 0, σ = c = 1, P = 0, ω = 1, (ξ, θ) = (1, 0), where E₁ = −1. -/
theorem wrong_lin1_eq {ω : ℝ} {P : ℝ → ℝ} {y σ c : ℝ → ℝ → ℝ} (hy : C2 y) (hσ : C2 σ) (hc : C2 c) {ξ θ : ℝ}
    (hξ : 0 < ξ) (hP : DifferentiableAt ℝ P θ) :
    LinE1 ω 2 σ c (Phy ω P y) (Phs ω P σ) (Phc ω P c) ξ θ =
      (P θ * ξ + 1 / ξ) * ps (E1 ω y σ c) ξ θ + P θ * ω * pt (E1 ω y σ c) ξ θ +
        (P θ + ω * deriv P θ - 3 / ξ ^ 2) * E1 ω y σ c ξ θ := by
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

/-- m₂ = 2 in place of 3: false at y = c = P = 0, σ = ξ, ω = 1, (ξ, θ) = (1, 0), where E₂ = 1 (`control_m2`). -/
theorem wrong_lin2_eq {ω : ℝ} {P : ℝ → ℝ} {y σ c : ℝ → ℝ → ℝ} (hy : C2 y) (hσ : C2 σ) (hc : C2 c) {ξ θ : ℝ}
    (hξ : 0 < ξ) (hP : DifferentiableAt ℝ P θ) :
    LinE2 ω 2 y c (Phy ω P y) (Phs ω P σ) (Phc ω P c) ξ θ =
      (P θ * ξ + 1 / ξ) * ps (E2 ω y σ c) ξ θ + P θ * ω * pt (E2 ω y σ c) ξ θ +
        (P θ + ω * deriv P θ - 2 / ξ ^ 2) * E2 ω y σ c ξ θ := by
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

/-- m₃ = 3 in place of 2: false at y = P = 0, c = ξ, (ξ, θ) = (1, 0), where E₃ = 1. -/
theorem wrong_lin3_eq {ω : ℝ} {P : ℝ → ℝ} {y c : ℝ → ℝ → ℝ} (hy : C2 y) (hc : C2 c) {ξ θ : ℝ} (hξ : 0 < ξ) :
    LinE3 y c (Phy ω P y) (Phc ω P c) ξ θ =
      (P θ * ξ + 1 / ξ) * ps (E3 y c) ξ θ + P θ * ω * pt (E3 y c) ξ θ +
        (P θ + ω * deriv P θ - 3 / ξ ^ 2) * E3 y c ξ θ := by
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

/-- g = 0 only on ξ > 1: false at g = min(ξ − 1, 0), ξ = 1/2, where g_ξ = 1. -/
theorem wrong_ps_of_zero {g : ℝ → ℝ → ℝ} (h : ∀ ξ θ, 1 < ξ → g ξ θ = 0) {ξ θ : ℝ} (hξ : 0 < ξ) : ps g ξ θ = 0 := by
  have ev : (fun x => g x θ) =ᶠ[𝓝 ξ] (fun _ => (0 : ℝ)) := by
    filter_upwards [lt_mem_nhds hξ] with x hx using h x θ hx
  rw [ps, ev.deriv_eq, deriv_const]

/-- g_θ = 1 in place of 0: false at g = 0. -/
theorem wrong_pt_of_zero {g : ℝ → ℝ → ℝ} (h : ∀ ξ θ, 0 < ξ → g ξ θ = 0) {ξ θ : ℝ} (hξ : 0 < ξ) : pt g ξ θ = 1 := by
  rw [pt, show (fun x => g ξ x) = fun _ => (0 : ℝ) from funext fun x => h ξ x hξ, deriv_const]

/-- λ = 1 in place of 2: false on the exact solution y = √2, σ = 0, c = ξ with P = 0, ω = 1, (ξ, θ) = (1, 0), where
LinE1 = √2 (`control_lambda_one`). -/
theorem wrong_mode2 {ω : ℝ} {P : ℝ → ℝ} {y σ c : ℝ → ℝ → ℝ} (hy : C2 y) (hσ : C2 σ) (hc : C2 c)
    (h : Inner ω y σ c) {ξ θ : ℝ} (hξ : 0 < ξ) (hP : DifferentiableAt ℝ P θ) :
    LinE1 ω 1 σ c (Phy ω P y) (Phs ω P σ) (Phc ω P c) ξ θ = 0 ∧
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

/-- e^τ in place of e^{2τ}: false at ω = θ = 1, where 1/t² = e². -/
theorem wrong_inv_tq_sq (ω θ : ℝ) : 1 / tq ω θ ^ 2 = Real.exp (θ / ω) := by
  rw [tq, neg_sq, ← Real.exp_nat_mul, one_div, ← Real.exp_neg]
  congr 1
  push_cast
  ring

/-- ·t² in place of /t²: false at f = ξ, P = 0, ω = 1, (ξ, θ) = (1, 1), where the derivative is e². -/
theorem wrong_curve {ω : ℝ} (hω : ω ≠ 0) (P : ℝ → ℝ) {f : ℝ → ℝ → ℝ} {ξ θ : ℝ} (hξ : 0 < ξ)
    (hf : DifferentiableAt ℝ (U2 f) (ξ, θ)) :
    HasDerivAt (fun ε => f (xi (sq ω ξ θ + ε) (Teps ω P ε (tq ω θ))) (th ω (Teps ω P ε (tq ω θ))))
      ((ps f ξ θ / ξ + P θ * Xf ω f ξ θ) * tq ω θ ^ 2) 0 := by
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

/-- /4 in place of /2: false at ω = ξ = 1, θ = 0, where s = 1/2. -/
theorem wrong_sq_eq (ω ξ θ : ℝ) : sq ω ξ θ = ξ ^ 2 * tq ω θ ^ 2 / 4 := by
  simp only [HeatForm.sq, tq]
  ring

/-- ·t² in place of /t²: false at y = 1, P = 0, ω = 1, (ξ, θ) = (1, 1), where Φ_y = −1 and t² = e⁻². -/
theorem wrong_fam_y {ω : ℝ} (hω : ω ≠ 0) (P : ℝ → ℝ) {y : ℝ → ℝ → ℝ} {ξ θ : ℝ} (hξ : 0 < ξ)
    (hy : DifferentiableAt ℝ (U2 y) (ξ, θ)) :
    HasDerivAt (fun ε => toY ω (Yr ε (Teps ω P ε) (Yh ω y)) ξ θ) (Phy ω P y ξ θ * tq ω θ ^ 2) 0 := by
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

/-- the weight of Φ_y in place of Φ_σ's: false at σ = 1, P = 0, ω = 1, (ξ, θ) = (1, 0), where Φ_σ = −2 and Φ_y(σ) = −1.
-/
theorem wrong_fam_s {ω : ℝ} (hω : ω ≠ 0) (P : ℝ → ℝ) {σ : ℝ → ℝ → ℝ} {ξ θ : ℝ} (hξ : 0 < ξ)
    (hσ : DifferentiableAt ℝ (U2 σ) (ξ, θ)) :
    HasDerivAt (fun ε => toS ω (Yr ε (Teps ω P ε) (Sh ω σ)) ξ θ) (Phy ω P σ ξ θ / tq ω θ ^ 2) 0 := by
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

/-- P − ωP′ in place of P + ωP′: false at P = id, ω = θ = 1, where P + ωP′ = 2 and P − ωP′ = 0. -/
theorem wrong_hasDerivAt_eta {ω : ℝ} (hω : ω ≠ 0) {P : ℝ → ℝ} {θ : ℝ} (hP : DifferentiableAt ℝ P θ) :
    HasDerivAt (eta ω P) ((P θ - ω * deriv P θ) / tq ω θ ^ 2) (tq ω θ) := by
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

/-- Φ_y(c) in place of Φ_c: false at c = 1, P = 0, ω = 1, (ξ, θ) = (1, 0), where Φ_c = 0 and Φ_y(c) = −1. -/
theorem wrong_fam_c {ω : ℝ} (hω : ω ≠ 0) {P : ℝ → ℝ} {c : ℝ → ℝ → ℝ} {ξ θ : ℝ} (hξ : 0 < ξ)
    (hc : DifferentiableAt ℝ (U2 c) (ξ, θ)) (hP : DifferentiableAt ℝ P θ) :
    HasDerivAt (fun ε => toC ω (Cr ε (Teps ω P ε) (Ch ω c)) ξ θ) (Phy ω P c ξ θ / tq ω θ ^ 2) 0 := by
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

/-- e^τ in place of e^{2τ} in the c derivative: false on the exact solution y = √2, σ = 0, c = ξ with P = 1, ω = 1, (ξ,
θ) = (1, 1), where Φ_c = 3. -/
theorem wrong_mode2_family {ω : ℝ} (hω : ω ≠ 0) {P : ℝ → ℝ} {y σ c : ℝ → ℝ → ℝ} (hy : C2 y) (hσ : C2 σ) (hc : C2 c)
    (h : Inner ω y σ c) {ξ θ : ℝ} (hξ : 0 < ξ) (hP : DifferentiableAt ℝ P θ) :
    HasDerivAt (fun ε => toY ω (Yr ε (Teps ω P ε) (Yh ω y)) ξ θ) (Real.exp (2 * θ / ω) * Phy ω P y ξ θ) 0 ∧
      HasDerivAt (fun ε => toS ω (Yr ε (Teps ω P ε) (Sh ω σ)) ξ θ) (Real.exp (2 * θ / ω) * Phs ω P σ ξ θ) 0 ∧
        HasDerivAt (fun ε => toC ω (Cr ε (Teps ω P ε) (Ch ω c)) ξ θ)
          (Real.exp (θ / ω) * Phc ω P c ξ θ) 0 ∧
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

/-- f_θ in place of f_ξ: false at f = ξ, where f_θ = 0. -/
theorem wrong_lps {f : ℝ → ℝ → ℝ} {ξ θ : ℝ} (h : DifferentiableAt ℝ (U2 f) (ξ, θ)) :
    HasDerivAt (fun x => f x θ) (pt f ξ θ) ξ := by
  have d := line_s h
  rw [show ps f ξ θ = fderiv ℝ (U2 f) (ξ, θ) (1, 0) from d.deriv]
  exact d

/-- the derivative at ξ in place of θ: false at f = θ², (ξ, θ) = (1, 0), where the sides are 2 and 0. -/
theorem wrong_lpt {f : ℝ → ℝ → ℝ} {ξ θ : ℝ} (h : DifferentiableAt ℝ (U2 f) (ξ, θ)) :
    HasDerivAt (fun x => f ξ x) (pt f ξ θ) ξ := by
  have d := line_t h
  rw [show pt f ξ θ = fderiv ℝ (U2 f) (ξ, θ) (0, 1) from d.deriv]
  exact d

/-- l in place of l/ω: false at ω = 2, l = 1, θ = 0. -/
theorem wrong_hasDerivAt_expl (ω l θ : ℝ) :
    HasDerivAt (fun x => Real.exp (l * x / ω)) (Real.exp (l * θ / ω) * l) θ :=
  ((((hasDerivAt_id' θ).const_mul l).div_const ω).exp).congr_deriv (by ring)

/-- no factor e^{λτ}: false at ε = l = ω = θ = 1, f = 0, u = ξ, where the sides are e and 1. -/
theorem wrong_ps_pert {ω l ε : ℝ} {f u : ℝ → ℝ → ℝ} {ξ θ : ℝ} (hf : DifferentiableAt ℝ (U2 f) (ξ, θ))
    (hu : DifferentiableAt ℝ (U2 u) (ξ, θ)) :
    ps (pert ω l ε f u) ξ θ = ps f ξ θ + ε * ps u ξ θ :=
  ((lps hf).add (((lps hu).const_mul (Real.exp (l * θ / ω))).const_mul ε)).deriv

/-- no term (λ/ω)u: false at ε = l = ω = 1, θ = 0, f = 0, u = 1, where the sides are 1 and 0. -/
theorem wrong_pt_pert {ω l ε : ℝ} {f u : ℝ → ℝ → ℝ} {ξ θ : ℝ} (hf : DifferentiableAt ℝ (U2 f) (ξ, θ))
    (hu : DifferentiableAt ℝ (U2 u) (ξ, θ)) :
    pt (pert ω l ε f u) ξ θ = pt f ξ θ + ε * (Real.exp (l * θ / ω) * pt u ξ θ) := by
  have h := (lpt hf).add (((hasDerivAt_expl ω l θ).mul (lpt hu)).const_mul ε)
  rw [show pt (pert ω l ε f u) ξ θ = deriv (fun x => f ξ x + ε * (Real.exp (l * x / ω) * u ξ x)) θ from rfl]
  exact (h.congr_deriv (by ring)).deriv

/-- 2b in place of b: false at b = 1. -/
theorem wrong_aff (a b : ℝ) : HasDerivAt (fun ε : ℝ => a + ε * b) (2 * b) 0 := by
  simpa using ((hasDerivAt_id' (0 : ℝ)).mul_const b).const_add a

/-- no factor e^{λτ}: false at l = ω = θ = 1, u = 1, y = σ = c = v = w = 0, ξ = 1, where LinE1 = 1. -/
theorem wrong_lin_E1 {ω l : ℝ} (hω : ω ≠ 0) {y σ c u v w : ℝ → ℝ → ℝ} {ξ θ : ℝ}
    (hy : DifferentiableAt ℝ (U2 y) (ξ, θ)) (hu : DifferentiableAt ℝ (U2 u) (ξ, θ)) :
    HasDerivAt (fun ε => E1 ω (pert ω l ε y u) (pert ω l ε σ v) (pert ω l ε c w) ξ θ)
      (LinE1 ω l σ c u v w ξ θ) 0 := by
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

/-- 2λ in place of λ: false at l = ω = 1, θ = 0, v = 1, y = σ = c = u = w = 0, ξ = 1, where the sides are 1 and 2. -/
theorem wrong_lin_E2 {ω l : ℝ} (hω : ω ≠ 0) {y σ c u v w : ℝ → ℝ → ℝ} {ξ θ : ℝ}
    (hy : DifferentiableAt ℝ (U2 y) (ξ, θ)) (hσ : DifferentiableAt ℝ (U2 σ) (ξ, θ))
    (hu : DifferentiableAt ℝ (U2 u) (ξ, θ)) (hv : DifferentiableAt ℝ (U2 v) (ξ, θ)) :
    HasDerivAt (fun ε => E2 ω (pert ω l ε y u) (pert ω l ε σ v) (pert ω l ε c w) ξ θ)
      (Real.exp (l * θ / ω) * LinE2 ω (2 * l) y c u v w ξ θ) 0 := by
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

/-- u and w swapped: false at w = ξ, y = c = u = 0, l = 0, (ξ, θ) = (1, 0), where the sides are 1 and 0. -/
theorem wrong_lin_E3 {ω l : ℝ} {y c u w : ℝ → ℝ → ℝ} {ξ θ : ℝ} (hc : DifferentiableAt ℝ (U2 c) (ξ, θ))
    (hw : DifferentiableAt ℝ (U2 w) (ξ, θ)) :
    HasDerivAt (fun ε => E3 (pert ω l ε y u) (pert ω l ε c w) ξ θ)
      (Real.exp (l * θ / ω) * LinE3 y c w u ξ θ) 0 := by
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

/-- η in place of −η: false at P = 1, ε = ω = 1, t = −1, where the sides are −2 and 0. -/
theorem wrong_minus_eta (ω ε : ℝ) (P : ℝ → ℝ) (t : ℝ) : t - ε * eta ω P t = Teps ω P ε t := by
  simp only [Teps, eta]
  ring

end

end DSS.Lambda2Linear
