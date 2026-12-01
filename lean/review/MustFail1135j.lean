import DSS

/-!
#1135: 57 mutated statements under the proof scripts of the true ones in `DSS/L2Forcing.lean` (row 23 of
proof/FORMAL.md, the ℓ = 2 forcing identity F̃⁽²⁾ + F̃⁽⁰⁾ = 𝓛₀[(0, Φ_s)]; the controls are not copied). This file
must NOT compile. From `lean/`:

    lake env lean review/MustFail1135j.lean      -- exit 1, with 59 errors (a script can fail at several steps)

It shows that those proof scripts do not close a false goal. Each mutated statement is false at the point its
docstring names; on the travelling background `wave` at (0, 0) the jets are P = (1, 2, 8, 48) and C = (1, 1, 3, 15),
and Φ_s = c_s = 1, Φ_st = 2, Φ_stt = 8, Φ_ss = 2, c_st = c_ss = 3, Y = S = Y_s = 2. Made by the scratch script
`mkmustfail1135j.py`, which copies each true theorem and changes only its statement.
-/

namespace DSS.L2Forcing

open DSS.L2Operator Filter Topology
open scoped ContDiff

noncomputable section

/-- Points near (s, t) moved by 1 in t: false for U the unit ball, s = t = 0. -/
theorem wrong_near_s {U : Set (ℝ × ℝ)} (hU : IsOpen U) {s t : ℝ} (h : (s, t) ∈ U) : ∀ᶠ x in 𝓝 s, (x, t + 1) ∈ U :=
  (continuous_id.prodMk continuous_const).continuousAt.preimage_mem_nhds (hU.mem_nhds h)

/-- Points near (s, t) moved by 1 in s: false for U the unit ball, s = t = 0. -/
theorem wrong_near_t {U : Set (ℝ × ℝ)} (hU : IsOpen U) {s t : ℝ} (h : (s, t) ∈ U) : ∀ᶠ x in 𝓝 t, (s + 1, x) ∈ U :=
  (continuous_const.prodMk continuous_id).continuousAt.preimage_mem_nhds (hU.mem_nhds h)

/-- Smoothness at (s + 1, t): false for U = {s < ½}, g = |s − 1|, s = t = 0. -/
theorem wrong_contDiffAt_of {U : Set (ℝ × ℝ)} {g : ℝ → ℝ → ℝ} (hU : IsOpen U) (hg : SmoothOn U g) {s t : ℝ}
    (h : (s, t) ∈ U) : ContDiffAt ℝ ∞ (U2 g) (s + 1, t) :=
  hg.contDiffAt (hU.mem_nhds h)

/-- The s-line's derivative as the t-direction: false for F = Prod.fst at (0, 0), 1 against 0. -/
theorem wrong_line_s {F : ℝ × ℝ → ℝ} {s t : ℝ} (hF : DifferentiableAt ℝ F (s, t)) :
    HasDerivAt (fun x => F (x, t)) (fderiv ℝ F (s, t) (0, 1)) s :=
  hF.hasFDerivAt.comp_hasDerivAt s ((hasDerivAt_id' s).prodMk (hasDerivAt_const s t))

/-- The t-line's derivative as the s-direction: false for F = Prod.snd at (0, 0), 1 against 0. -/
theorem wrong_line_t {F : ℝ × ℝ → ℝ} {s t : ℝ} (hF : DifferentiableAt ℝ F (s, t)) :
    HasDerivAt (fun x => F (s, x)) (fderiv ℝ F (s, t) (1, 0)) t :=
  hF.hasFDerivAt.comp_hasDerivAt t ((hasDerivAt_const t s).prodMk (hasDerivAt_id' t))

/-- ∂_s as ∂_t: false for U = ℝ², g(s, t) = s. -/
theorem wrong_has_ps {U : Set (ℝ × ℝ)} {g : ℝ → ℝ → ℝ} (hU : IsOpen U) (hg : SmoothOn U g) {s t : ℝ} (h : (s, t) ∈ U) :
    HasDerivAt (fun x => g x t) (pt g s t) s := by
  have d := line_s ((contDiffAt_of hU hg h).differentiableAt (by simp))
  rw [show ps g s t = fderiv ℝ (U2 g) (s, t) (1, 0) from d.deriv]
  exact d

/-- ∂_t as ∂_s: false for U = ℝ², g(s, t) = t. -/
theorem wrong_has_pt {U : Set (ℝ × ℝ)} {g : ℝ → ℝ → ℝ} (hU : IsOpen U) (hg : SmoothOn U g) {s t : ℝ} (h : (s, t) ∈ U) :
    HasDerivAt (fun x => g s x) (ps g s t) t := by
  have d := line_t ((contDiffAt_of hU hg h).differentiableAt (by simp))
  rw [show pt g s t = fderiv ℝ (U2 g) (s, t) (0, 1) from d.deriv]
  exact d

/-- ∂_t g smooth on all of ℝ²: false for U = {t > 0}, g(s, t) = |t|, where ∂_t g is the sign of t. -/
theorem wrong_smooth_pt {U : Set (ℝ × ℝ)} {g : ℝ → ℝ → ℝ} (hU : IsOpen U) (hg : SmoothOn U g) :
    SmoothOn Set.univ (pt g) := by
  have hd : ContDiffOn ℝ ∞ (fun p => fderiv ℝ (U2 g) p ((0 : ℝ), (1 : ℝ))) U :=
    (hg.fderiv_of_isOpen hU (by simp)).clm_apply contDiffOn_const
  refine hd.congr fun p hp => ?_
  exact (line_t (s := p.1) (t := p.2) ((contDiffAt_of hU hg hp).differentiableAt (by simp))).deriv

/-- ∂_s g smooth on all of ℝ²: false for U = {s > 0}, g(s, t) = |s|, where ∂_s g is the sign of s. -/
theorem wrong_smooth_ps {U : Set (ℝ × ℝ)} {g : ℝ → ℝ → ℝ} (hU : IsOpen U) (hg : SmoothOn U g) :
    SmoothOn Set.univ (ps g) := by
  have hd : ContDiffOn ℝ ∞ (fun p => fderiv ℝ (U2 g) p ((1 : ℝ), (0 : ℝ))) U :=
    (hg.fderiv_of_isOpen hU (by simp)).clm_apply contDiffOn_const
  refine hd.congr fun p hp => ?_
  exact (line_s (s := p.1) (t := p.2) ((contDiffAt_of hU hg hp).differentiableAt (by simp))).deriv

/-- ∂_s∂_t g = ∂_t∂_t g: false for U = ℝ², g(s, t) = st, 1 against 0. -/
theorem wrong_comm {U : Set (ℝ × ℝ)} {g : ℝ → ℝ → ℝ} (hU : IsOpen U) (hg : SmoothOn U g) {s t : ℝ} (h : (s, t) ∈ U) :
    ps (pt g) s t = pt (pt g) s t := by
  have hG := contDiffAt_of hU hg h
  have h2 : DifferentiableAt ℝ (fderiv ℝ (U2 g)) (s, t) :=
    (hG.fderiv_right (m := ∞) (by simp)).differentiableAt (by simp)
  have k : ∀ w : ℝ × ℝ, HasFDerivAt (fun p => fderiv ℝ (U2 g) p w) ((fderiv ℝ (fderiv ℝ (U2 g)) (s, t)).flip w)
      (s, t) := by
    intro w
    simpa using h2.hasFDerivAt.clm_apply (hasFDerivAt_const w (s, t))
  have e1 : ps (pt g) s t = fderiv ℝ (fderiv ℝ (U2 g)) (s, t) (1, 0) (0, 1) := by
    have d := (k (0, 1)).comp_hasDerivAt s ((hasDerivAt_id' s).prodMk (hasDerivAt_const s t))
    have ev : (fun x => pt g x t) =ᶠ[𝓝 s] (fun x => fderiv ℝ (U2 g) (x, t) (0, 1)) := by
      filter_upwards [near_s hU h] with x hx
      exact (line_t ((contDiffAt_of hU hg hx).differentiableAt (by simp))).deriv
    exact (d.congr_of_eventuallyEq ev).deriv.trans (ContinuousLinearMap.flip_apply _ _ _)
  have e2 : pt (ps g) s t = fderiv ℝ (fderiv ℝ (U2 g)) (s, t) (0, 1) (1, 0) := by
    have d := (k (1, 0)).comp_hasDerivAt t ((hasDerivAt_const t s).prodMk (hasDerivAt_id' t))
    have ev : (fun x => ps g s x) =ᶠ[𝓝 t] (fun x => fderiv ℝ (U2 g) (s, x) (1, 0)) := by
      filter_upwards [near_t hU h] with x hx
      exact (line_s ((contDiffAt_of hU hg hx).differentiableAt (by simp))).deriv
    exact (d.congr_of_eventuallyEq ev).deriv.trans (ContinuousLinearMap.flip_apply _ _ _)
  rw [e1, e2]
  exact hG.isSymmSndFDerivAt (by simp) _ _

/-- Twice the derivative: false for U = ℝ², g(s, t) = t, e = id, v = 1. -/
theorem wrong_pt_of_eq {U : Set (ℝ × ℝ)} (hU : IsOpen U) {g : ℝ → ℝ → ℝ} {e : ℝ → ℝ} {s t v : ℝ} (h : (s, t) ∈ U)
    (hd : HasDerivAt e v t) (heq : ∀ x, (s, x) ∈ U → g s x = e x) : pt g s t = 2 * v :=
  (hd.congr_of_eventuallyEq (by filter_upwards [near_t hU h] with x hx using heq x hx)).deriv

/-- Twice the derivative: false for U = ℝ², g(s, t) = s, e = id, v = 1. -/
theorem wrong_ps_of_eq {U : Set (ℝ × ℝ)} (hU : IsOpen U) {g : ℝ → ℝ → ℝ} {e : ℝ → ℝ} {s t v : ℝ} (h : (s, t) ∈ U)
    (hd : HasDerivAt e v s) (heq : ∀ x, (x, t) ∈ U → g x t = e x) : ps g s t = 2 * v :=
  (hd.congr_of_eventuallyEq (by filter_upwards [near_s hU h] with x hx using heq x hx)).deriv

/-- Agreement on the t-line fixing ∂_s: false for U = ℝ², s = 0, f = 0, g(s, t) = s. -/
theorem wrong_pt_congr {U : Set (ℝ × ℝ)} (hU : IsOpen U) {f g : ℝ → ℝ → ℝ} {s t : ℝ} (h : (s, t) ∈ U)
    (heq : ∀ x, (s, x) ∈ U → f s x = g s x) : ps f s t = ps g s t :=
  Filter.EventuallyEq.deriv_eq (by filter_upwards [near_t hU h] with x hx using heq x hx)

/-- ∂_t 0 = 1: false. -/
theorem wrong_pt_zero : pt (fun _ _ => (0 : ℝ)) = fun _ _ => 1 := by
  funext s t; simp [pt]

/-- ∂_s 0 = 1: false. -/
theorem wrong_ps_zero : ps (fun _ _ => (0 : ℝ)) = fun _ _ => 1 := by
  funext s t; simp [ps]

/-- F̃⁽²⁾ − F̃⁽⁰⁾ = G in W: false at P₁ = P₂ = C₀ = 1, the other jets 0, where it is −16 against −4. -/
theorem wrong_sum_W_jet (j : Jet) (h : j.C0 ≠ 0) : F2W j - F0W j = GW j := by
  obtain ⟨P1, P2, P3, P4, C0, C1, C2, C3⟩ := j
  simp only at h
  simp only [F2W, F0W, GW]
  field_simp
  ring

/-- F̃⁽²⁾ − F̃⁽⁰⁾ = G in E^t_t: false at P₁ = C₀ = 1, the other jets 0, where it is 8 against 0. -/
theorem wrong_sum_E_jet (j : Jet) (h : j.C0 ≠ 0) : F2E j - F0E j = GE j := by
  obtain ⟨P1, P2, P3, P4, C0, C1, C2, C3⟩ := j
  simp only at h
  simp only [F2E, F0E, GE]
  field_simp
  ring

section OnShell

variable {U : Set (ℝ × ℝ)} {c Φ : ℝ → ℝ → ℝ} (B : Background U c Φ) {s t : ℝ}

include B

/-- Φ_s with the sign flipped: false on the travelling background `wave` at (0, 0), where Φ_s = 1. -/
theorem wrong_phi_s (h : (s, t) ∈ U) : ps Φ s t = -phiS (jet c Φ s t) := by
  have hc := B.c_ne s t h
  have d := (has_pt B.isOpen (smooth_pt B.isOpen B.smooth_Φ) h).fun_div (has_pt B.isOpen B.smooth_c h) hc
  have e : pt (fun s t => pt Φ s t / c s t) s t = _ := d.deriv
  rw [B.eq_Φ s t h, e]
  simp only [phiS, jet]
  field_simp

/-- Twice c_s: false on the travelling background `wave` at (0, 0), where c_s = 1. -/
theorem wrong_c_s (h : (s, t) ∈ U) : ps c s t = 2 * cS (jet c Φ s t) := B.eq_c s t h

/-- Φ_st as Φ_stt: false on the travelling background `wave` at (0, 0), 2 against 8. -/
theorem wrong_phi_st (h : (s, t) ∈ U) : pt (ps Φ) s t = phiSTT (jet c Φ s t) := by
  have hU := B.isOpen
  have hc := B.c_ne s t h
  have d0 := has_pt hU B.smooth_c h
  have d1 := has_pt hU (smooth_pt hU B.smooth_c) h
  have p1 := has_pt hU (smooth_pt hU B.smooth_Φ) h
  have p2 := has_pt hU (smooth_pt hU (smooth_pt hU B.smooth_Φ)) h
  rw [pt_of_eq hU h (((d0.fun_mul p2).fun_sub (d1.fun_mul p1)).fun_div (d0.fun_pow 3) (pow_ne_zero 3 hc))
    (fun x hx => phi_s B hx)]
  simp only [phiST, jet]
  field_simp
  ring

/-- Φ_stt as Φ_st: false on the travelling background `wave` at (0, 0), 8 against 2. -/
theorem wrong_phi_stt (h : (s, t) ∈ U) : pt (pt (ps Φ)) s t = phiST (jet c Φ s t) := by
  have hU := B.isOpen
  have hc := B.c_ne s t h
  have d0 := has_pt hU B.smooth_c h
  have d1 := has_pt hU (smooth_pt hU B.smooth_c) h
  have d2 := has_pt hU (smooth_pt hU (smooth_pt hU B.smooth_c)) h
  have p1 := has_pt hU (smooth_pt hU B.smooth_Φ) h
  have p2 := has_pt hU (smooth_pt hU (smooth_pt hU B.smooth_Φ)) h
  have p3 := has_pt hU (smooth_pt hU (smooth_pt hU (smooth_pt hU B.smooth_Φ))) h
  have k := ((((((d0.fun_pow 2).fun_mul p3).fun_sub (((d0.const_mul 3).fun_mul d1).fun_mul p2)).fun_sub
    ((d0.fun_mul d2).fun_mul p1)).fun_add (((d1.fun_pow 2).const_mul 3).fun_mul p1)).fun_div (d0.fun_pow 4)
    (pow_ne_zero 4 hc))
  rw [pt_of_eq hU h k (fun x hx => by rw [phi_st B hx]; simp only [phiST, jet])]
  simp only [phiSTT, jet]
  field_simp
  ring

/-- c_st as c_s: false on the travelling background `wave` at (0, 0), 3 against 1. -/
theorem wrong_c_st (h : (s, t) ∈ U) : pt (ps c) s t = cS (jet c Φ s t) := by
  have hU := B.isOpen
  have hc := B.c_ne s t h
  have d0 := has_pt hU B.smooth_c h
  have p1 := has_pt hU (smooth_pt hU B.smooth_Φ) h
  rw [pt_of_eq hU h ((p1.fun_pow 2).fun_div d0 hc) (fun x hx => B.eq_c s x hx)]
  simp only [cST, jet]
  field_simp
  ring

/-- ∂_sΦ_t as Φ_s: false on the travelling background `wave` at (0, 0), 2 against 1. -/
theorem wrong_ps_P1 (h : (s, t) ∈ U) : ps (pt Φ) s t = phiS (jet c Φ s t) := by
  rw [comm B.isOpen B.smooth_Φ h, phi_st B h]

/-- ∂_s c_t as c_s: false on the travelling background `wave` at (0, 0), 3 against 1. -/
theorem wrong_ps_C1 (h : (s, t) ∈ U) : ps (pt c) s t = cS (jet c Φ s t) := by
  rw [comm B.isOpen B.smooth_c h, c_st B h]

/-- ∂_sΦ_tt as Φ_st: false on the travelling background `wave` at (0, 0), 8 against 2. -/
theorem wrong_ps_P2 (h : (s, t) ∈ U) : ps (pt (pt Φ)) s t = phiST (jet c Φ s t) := by
  have hU := B.isOpen
  rw [comm hU (smooth_pt hU B.smooth_Φ) h, pt_congr hU h (fun x hx => comm hU B.smooth_Φ hx), phi_stt B h]

/-- Φ_ss as Φ_stt: false on the travelling background `wave` at (0, 0), 2 against 8. -/
theorem wrong_phi_ss (h : (s, t) ∈ U) : ps (ps Φ) s t = phiSTT (jet c Φ s t) := by
  have hU := B.isOpen
  have hc := B.c_ne s t h
  have e0 := has_ps hU B.smooth_c h
  have e1 := has_ps hU (smooth_pt hU B.smooth_c) h
  have q1 := has_ps hU (smooth_pt hU B.smooth_Φ) h
  have q2 := has_ps hU (smooth_pt hU (smooth_pt hU B.smooth_Φ)) h
  rw [ps_of_eq hU h (((e0.fun_mul q2).fun_sub (e1.fun_mul q1)).fun_div (e0.fun_pow 3) (pow_ne_zero 3 hc))
    (fun x hx => phi_s B hx), c_s B h, ps_P2 B h, ps_C1 B h, ps_P1 B h]
  simp only [phiSS, phiSTT, phiST, cST, cS, jet]
  field_simp
  ring

/-- c_ss as c_s: false on the travelling background `wave` at (0, 0), 3 against 1. -/
theorem wrong_c_ss (h : (s, t) ∈ U) : ps (ps c) s t = cS (jet c Φ s t) := by
  have hU := B.isOpen
  have hc := B.c_ne s t h
  have e0 := has_ps hU B.smooth_c h
  have q1 := has_ps hU (smooth_pt hU B.smooth_Φ) h
  rw [ps_of_eq hU h ((q1.fun_pow 2).fun_div e0 hc) (fun x hx => B.eq_c x t hx), c_s B h, ps_P1 B h]
  simp only [cSS, phiST, cS, jet]
  field_simp
  ring

/-- F̃⁽²⁾ − F̃⁽⁰⁾ = 𝓛₀[(0, Φ_s)] in W: false on the travelling background `wave` at (0, 0), 8 against −4. -/
theorem wrong_sum_W (h : (s, t) ∈ U) :
    F2W (jet c Φ s t) - F0W (jet c Φ s t) = W0 c Φ (fun _ _ => 0) (ps Φ) (fun _ _ => 0) (fun _ _ => 0) s t := by
  have hc := B.c_ne s t h
  simp only [W0, pt_zero]
  rw [phi_ss B h, phi_stt B h, phi_st B h]
  simp only [F2W, F0W, phiSS, phiSTT, phiST, jet]
  field_simp
  ring

/-- F̃⁽²⁾ − F̃⁽⁰⁾ = 𝓛₀[(0, Φ_s)] in E^t_t: false on the travelling background `wave` at (0, 0), 0 against 4. -/
theorem wrong_sum_E (h : (s, t) ∈ U) :
    F2E (jet c Φ s t) - F0E (jet c Φ s t) = E0 1 c Φ (fun _ _ => 0) (ps Φ) (fun _ _ => 0) (fun _ _ => 0) s t := by
  have hc := B.c_ne s t h
  simp only [E0, pt_zero, ps_zero]
  rw [phi_st B h]
  simp only [F2E, F0E, phiST, jet]
  field_simp
  ring

/-- G[W] = +4c_sΦ_s/c: false on the travelling background `wave` at (0, 0), −4 against 4. -/
theorem wrong_G_W (h : (s, t) ∈ U) :
    W0 c Φ (fun _ _ => 0) (ps Φ) (fun _ _ => 0) (fun _ _ => 0) s t = 4 * ps c s t * ps Φ s t / c s t := by
  have hc := B.c_ne s t h
  rw [← sum_W B h, sum_W_jet _ hc, c_s B h, phi_s B h]
  simp only [GW, cS, phiS, jet]
  field_simp

/-- G[E^t_t] with Φ_s for Φ_ts: false on the travelling background `wave` at (0, 0), 4 against 2. -/
theorem wrong_G_E (h : (s, t) ∈ U) :
    E0 1 c Φ (fun _ _ => 0) (ps Φ) (fun _ _ => 0) (fun _ _ => 0) s t = 2 * pt Φ s t * ps Φ s t / c s t ^ 2 := by
  simp only [E0, pt_zero, ps_zero]
  rw [comm B.isOpen B.smooth_Φ h]
  ring

/-- The stored G[E^t_t] as the W row: false on the travelling background `wave` at (0, 0), 4 against −4. -/
theorem wrong_GW_eq (h : (s, t) ∈ U) :
    GE (jet c Φ s t) = W0 c Φ (fun _ _ => 0) (ps Φ) (fun _ _ => 0) (fun _ _ => 0) s t := by
  rw [← sum_W B h, sum_W_jet _ (B.c_ne s t h)]

/-- The stored G[W] as the E^t_t row: false on the travelling background `wave` at (0, 0), −4 against 4. -/
theorem wrong_GE_eq (h : (s, t) ∈ U) :
    GW (jet c Φ s t) = E0 1 c Φ (fun _ _ => 0) (ps Φ) (fun _ _ => 0) (fun _ _ => 0) s t := by
  rw [← sum_E B h, sum_E_jet _ (B.c_ne s t h)]

/-- The translation with its scalar half's sign flipped solving W: false on the travelling background `wave` at (0, 0),
where it is −2G[W] = 8. -/
theorem wrong_translation_W (h : (s, t) ∈ U) :
    W0 c Φ (ps c) (fun s t => -ps Φ s t) (fun _ _ => 0) (fun _ _ => 0) s t = 0 := by
  have hc := B.c_ne s t h
  simp only [W0, pt_zero]
  rw [phi_ss B h, phi_stt B h, c_st B h, phi_st B h, c_s B h]
  simp only [phiSS, phiSTT, cST, phiST, cS, jet]
  field_simp
  ring

/-- The translation with its scalar half's sign flipped solving E^t_t: false on the travelling background `wave` at (0,
0), where it is −2G[E^t_t] = −8. -/
theorem wrong_translation_E (h : (s, t) ∈ U) :
    E0 1 c Φ (ps c) (fun s t => -ps Φ s t) (fun _ _ => 0) (fun _ _ => 0) s t = 0 := by
  have hc := B.c_ne s t h
  simp only [E0, pt_zero]
  rw [c_ss B h, phi_st B h, c_s B h]
  simp only [cSS, phiST, cS, jet]
  field_simp
  ring

/-- 𝓛₀[(c_s, 0)] = +(F̃⁽²⁾ + F̃⁽⁰⁾) in W: false on the travelling background `wave` at (0, 0), 4 against −4. -/
theorem wrong_lapse_W (h : (s, t) ∈ U) :
    W0 c Φ (ps c) (fun _ _ => 0) (fun _ _ => 0) (fun _ _ => 0) s t = F2W (jet c Φ s t) + F0W (jet c Φ s t) := by
  have hc := B.c_ne s t h
  simp only [W0, pt_zero, ps_zero]
  rw [c_st B h, c_s B h]
  simp only [F2W, F0W, cST, cS, jet]
  field_simp
  ring

/-- 𝓛₀[(c_s, 0)] = +(F̃⁽²⁾ + F̃⁽⁰⁾) in E^t_t: false on the travelling background `wave` at (0, 0), −4 against 4. -/
theorem wrong_lapse_E (h : (s, t) ∈ U) :
    E0 1 c Φ (ps c) (fun _ _ => 0) (fun _ _ => 0) (fun _ _ => 0) s t = F2E (jet c Φ s t) + F0E (jet c Φ s t) := by
  have hc := B.c_ne s t h
  simp only [E0, pt_zero]
  rw [c_ss B h, c_s B h]
  simp only [F2E, F0E, cSS, cS, jet]
  field_simp
  ring

/-- Y_s as Φ_s: false on the travelling background `wave` at (0, 0), 2 against 1. -/
theorem wrong_Y_s (h : (s, t) ∈ U) : ps (Yh c Φ) s t = phiS (jet c Φ s t) := by
  have hU := B.isOpen
  have hc := B.c_ne s t h
  have k := ((has_ps hU (smooth_pt hU B.smooth_Φ) h).const_mul 2).fun_div (has_ps hU B.smooth_c h) hc
  have e : ps (Yh c Φ) s t = _ := k.deriv
  rw [e, c_s B h, ps_P1 B h]
  simp only [YS, phiST, cS, jet]
  field_simp
  ring

omit B in
/-- S_s = Φ_ss: false for Φ = s²/2, 2 against 1. -/
theorem wrong_S_s : ps (Sh Φ) s t = ps (ps Φ) s t := by
  show deriv (fun x => 2 * ps Φ x t) s = _
  rw [deriv_const_mul_field']
  rfl

/-- F̃⁽²⁾[W] = S_s + ¼Y²S: false on the travelling background `wave` at (0, 0), 2 against 6. -/
theorem wrong_F2W_heat (h : (s, t) ∈ U) : F2W (jet c Φ s t) = ps (Sh Φ) s t + Yh c Φ s t ^ 2 * Sh Φ s t / 4 := by
  have hc := B.c_ne s t h
  rw [S_s, phi_ss B h]
  simp only [Yh, Sh]
  rw [phi_s B h]
  simp only [F2W, phiSS, phiS, jet]
  field_simp
  ring

/-- F̃⁽⁰⁾[W] = S_s − ¼Y²S: false on the travelling background `wave` at (0, 0), −6 against 2. -/
theorem wrong_F0W_heat (h : (s, t) ∈ U) : F0W (jet c Φ s t) = ps (Sh Φ) s t - Yh c Φ s t ^ 2 * Sh Φ s t / 4 := by
  have hc := B.c_ne s t h
  rw [S_s, phi_ss B h]
  simp only [Yh, Sh]
  rw [phi_s B h]
  simp only [F0W, phiSS, phiS, jet]
  field_simp
  ring

/-- F̃⁽²⁾[E^t_t] = ½S² + ½YY_s + ⅛Y⁴: false on the travelling background `wave` at (0, 0), 2 against 6. -/
theorem wrong_F2E_heat (h : (s, t) ∈ U) :
    F2E (jet c Φ s t) = Sh Φ s t ^ 2 / 2 + Yh c Φ s t * ps (Yh c Φ) s t / 2 + Yh c Φ s t ^ 4 / 8 := by
  have hc := B.c_ne s t h
  rw [Y_s B h]
  simp only [Yh, Sh]
  rw [phi_s B h]
  simp only [F2E, YS, phiS, jet]
  field_simp
  ring

/-- F̃⁽⁰⁾[E^t_t] = ½S² + YY_s: false on the travelling background `wave` at (0, 0), 2 against 6. -/
theorem wrong_F0E_heat (h : (s, t) ∈ U) :
    F0E (jet c Φ s t) = Sh Φ s t ^ 2 / 2 + Yh c Φ s t * ps (Yh c Φ) s t := by
  have hc := B.c_ne s t h
  rw [Y_s B h]
  simp only [Yh, Sh]
  rw [phi_s B h]
  simp only [F0E, YS, phiS, jet]
  field_simp
  ring

/-- 𝓛₀[(0, Φ_s)] = −¼Y²S in W: false on the travelling background `wave` at (0, 0), −4 against −2. -/
theorem wrong_G_W_heat (h : (s, t) ∈ U) :
    W0 c Φ (fun _ _ => 0) (ps Φ) (fun _ _ => 0) (fun _ _ => 0) s t = -(Yh c Φ s t ^ 2 * Sh Φ s t / 4) := by
  rw [← sum_W B h, F2W_heat B h, F0W_heat B h]
  ring

/-- 𝓛₀[(0, Φ_s)] = ½YY_s − ⅛Y⁴ in E^t_t: false on the travelling background `wave` at (0, 0), 4 against 0. -/
theorem wrong_G_E_heat (h : (s, t) ∈ U) :
    E0 1 c Φ (fun _ _ => 0) (ps Φ) (fun _ _ => 0) (fun _ _ => 0) s t
      = Yh c Φ s t * ps (Yh c Φ) s t / 2 - Yh c Φ s t ^ 4 / 8 := by
  rw [← sum_E B h, F2E_heat B h, F0E_heat B h]
  ring

end OnShell

/-- ∂_s w = 2: false, it is −2. -/
theorem wrong_dw_s (s t : ℝ) : HasDerivAt (fun x => 1 - 2 * x - 2 * t) 2 s :=
  ((((hasDerivAt_id' s).const_mul 2).const_sub 1).sub_const (2 * t)).congr_deriv (by ring)

/-- ∂_t w = 2: false, it is −2. -/
theorem wrong_dw_t (s t : ℝ) : HasDerivAt (fun x => 1 - 2 * s - 2 * x) 2 t :=
  (((hasDerivAt_id' t).const_mul 2).const_sub (1 - 2 * s)).congr_deriv (by ring)

/-- c ≠ 1 on w > 0: false at (0, 0). -/
theorem wrong_cw_ne {s t : ℝ} (hw : 0 < 1 - 2 * s - 2 * t) : cw s t ≠ 1 :=
  inv_ne_zero (Real.sqrt_pos.2 hw).ne'

/-- c_s = c²: false at (0, 3/8), where c = 2. -/
theorem wrong_ps_cw {s t : ℝ} (hw : 0 < 1 - 2 * s - 2 * t) : ps cw s t = cw s t ^ 2 := by
  have r0 := (Real.sqrt_pos.2 hw).ne'
  rw [show ps cw s t = _ from (((dw_s s t).sqrt hw.ne').inv r0).deriv]
  simp only [cw]
  field_simp

/-- c_t = c²: false at (0, 3/8), where c = 2. -/
theorem wrong_pt_cw {s t : ℝ} (hw : 0 < 1 - 2 * s - 2 * t) : pt cw s t = cw s t ^ 2 := by
  have r0 := (Real.sqrt_pos.2 hw).ne'
  rw [show pt cw s t = _ from (((dw_t s t).sqrt hw.ne').inv r0).deriv]
  simp only [cw]
  field_simp

/-- Φ_s = c³: false at (0, 3/8), where c = 2. -/
theorem wrong_ps_Φw {s t : ℝ} (hw : 0 < 1 - 2 * s - 2 * t) : ps Φw s t = cw s t ^ 3 := by
  rw [show ps Φw s t = _ from (((dw_s s t).log hw.ne').fun_neg.div_const 2).deriv]
  simp only [cw]
  rw [inv_pow, Real.sq_sqrt hw.le]
  field_simp

/-- Φ_t = c³: false at (0, 3/8), where c = 2. -/
theorem wrong_pt_Φw {s t : ℝ} (hw : 0 < 1 - 2 * s - 2 * t) : pt Φw s t = cw s t ^ 3 := by
  rw [show pt Φw s t = _ from (((dw_t s t).log hw.ne').fun_neg.div_const 2).deriv]
  simp only [cw]
  rw [inv_pow, Real.sq_sqrt hw.le]
  field_simp

/-- (c, 2Φ) as a background: false, c_s = c³ while (2Φ_t)²/c = 4c³. -/
theorem wrong_wave : Background Uw cw (fun s t => 2 * Φw s t) := by
  have hU : IsOpen Uw := isOpen_lt continuous_const (by fun_prop)
  have hw : ContDiffOn ℝ ∞ (fun p : ℝ × ℝ => 1 - 2 * p.1 - 2 * p.2) Uw := by fun_prop
  refine ⟨hU, ?_, ?_, fun s t h => cw_ne h, fun s t h => ?_, fun s t h => ?_⟩
  · exact (hw.sqrt fun p hp => hp.ne').inv fun p hp => (Real.sqrt_pos.2 hp).ne'
  · exact (hw.log fun p hp => hp.ne').neg.div_const 2
  · have := cw_ne h
    rw [ps_cw h, pt_Φw h]
    field_simp
  · have := cw_ne h
    have e : pt (fun s t => pt Φw s t / cw s t) s t = pt cw s t :=
      pt_congr hU h fun x hx => by
        have := cw_ne hx
        rw [pt_Φw hx]
        field_simp
    rw [ps_Φw h, e, pt_cw h]
    field_simp

/-- (1, 0) in w > 0: false, w = −1. -/
theorem wrong_mem0 : ((1 : ℝ), (0 : ℝ)) ∈ Uw := by
  show (0 : ℝ) < 1 - 2 * 0 - 2 * 0
  norm_num

/-- c(0, 0) = 2: false, it is 1. -/
theorem wrong_cw0 : cw 0 0 = 2 := by
  simp [cw]

/-- G[W] = 4 at (0, 0): false, it is −4. -/
theorem wrong_wave_GW : W0 cw Φw (fun _ _ => 0) (ps Φw) (fun _ _ => 0) (fun _ _ => 0) 0 0 = 4 := by
  rw [G_W wave mem0, ps_cw mem0, ps_Φw mem0, cw0]
  norm_num

/-- G[E^t_t] = −4 at (0, 0): false, it is 4. -/
theorem wrong_wave_GE : E0 1 cw Φw (fun _ _ => 0) (ps Φw) (fun _ _ => 0) (fun _ _ => 0) 0 0 = -4 := by
  have k := ((has_ps wave.isOpen wave.smooth_c mem0).fun_pow 2)
  rw [G_E wave mem0, pt_Φw mem0,
    ps_of_eq wave.isOpen mem0 k (fun x hx => pt_Φw (t := 0) hx), ps_cw mem0, cw0]
  norm_num

end

end DSS.L2Forcing
