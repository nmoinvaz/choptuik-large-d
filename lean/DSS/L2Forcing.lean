import DSS.L2Operator

/-!
# The ℓ = 2 forcing: F̃⁽²⁾ + F̃⁽⁰⁾ = 𝓛₀[(0, Φ_s)] (notes/L2_MODE.md §9.2; #1135, row 23)

notes/L2_MODE.md §9.2 prints the ℓ = 2 forcing F̃⁽²⁾ and the ℓ = 0 shift's forcing F̃⁽⁰⁾ in the W and E^t_t rows, per
unit e, as rational functions of the t-jets P_k = ∂_t^kΦ and C_k = ∂_t^k c of the n = ∞ background (κ = 1).
`F2W`, `F2E`, `F0W`, `F0E`, `GW` and `GE` are transcribed from `solver/inner_pert/data/l2_c2_forcing.json` (`l2`, `l0`
and `G`). The background is `Background`: c and Φ smooth on an open set U of the (s, t) plane, c ≠ 0, and the leading
rules of `l2_mode.rhs`, c_s = Φ_t²/c and Φ_s = c⁻¹(c⁻¹Φ_t)_t. 𝓛₀ is row 22's `W0` and `E0`. This file proves:

1. the s-derivatives Φ_s, Φ_st, Φ_stt, Φ_ss, c_s, c_st, c_ss and Y_s on the background as rational functions of the
   jets (`phi_s`, …, `Y_s`); Φ_ss uses Schwarz's theorem, ∂_s∂_t = ∂_t∂_s on smooth fields (`comm`);
2. **the identity** F̃⁽²⁾ + F̃⁽⁰⁾ = 𝓛₀[(δc, δΦ) = (0, Φ_s)] in both rows (`sum_W`, `sum_E`), with right-hand sides
   −4c_sΦ_s/c and 2Φ_tΦ_ts/c² as §9.2 prints them (`G_W`, `G_E`), and the stored G equal to them (`GW_eq`, `GE_eq`);
3. L2_C2_REVIEW finding 2, the forms in FIRST_ORDER.md's heat variables Y = 2Φ_t/c and S = 2Φ_s:
   F̃⁽²⁾ = (S_s − ¼Y²S, ½S² − ½YY_s + ⅛Y⁴) and F̃⁽⁰⁾ = (−S_s − ¼Y²S, −½S² + YY_s) in (W, E^t_t) (`F2W_heat`, …);
4. finding 3: the s-translation solves the ℓ = 0 problem, 𝓛₀[(c_s, Φ_s)] = 0 (`translation_W`, `translation_E`), so
   its lapse half gives 𝓛₀[(c_s, 0)] = −(F̃⁽²⁾ + F̃⁽⁰⁾) (`lapse_W`, `lapse_E`), §9.2's control;
5. non-vacuity: the travelling solution c = w^(-1/2), Φ = −½ log w, w = 1 − 2s − 2t, is a background (`wave`), with
   G = (−4, 4) at (0, 0) (`wave_GW`, `wave_GE`). On it the identity with the sign of G flipped, and with the lapse half
   in place of (0, Φ_s), are false (`control_sign_W`, `control_sign_E`, `control_lapse_W`, `control_lapse_E`).

Not proved here: that the stored F̃⁽²⁾ and F̃⁽⁰⁾ are the O(1/n) residuals of the ℓ = 2 deformation and of the ℓ = 0
shift (`l2_c2_forcing.py` derives them; their transcription from its JSON is the trusted step), κ ≠ 1, and the O(1/n)
part of the background.
-/

namespace DSS.L2Forcing

open DSS.L2Operator Filter Topology
open scoped ContDiff

noncomputable section

/-! ## Partial derivatives of smooth fields on an open set -/

/-- A field of (s, t) as a function on ℝ². -/
def U2 (g : ℝ → ℝ → ℝ) : ℝ × ℝ → ℝ := fun p => g p.1 p.2

/-- g is C^∞ on the set U of the (s, t) plane. -/
def SmoothOn (U : Set (ℝ × ℝ)) (g : ℝ → ℝ → ℝ) : Prop := ContDiffOn ℝ ∞ (U2 g) U

theorem near_s {U : Set (ℝ × ℝ)} (hU : IsOpen U) {s t : ℝ} (h : (s, t) ∈ U) : ∀ᶠ x in 𝓝 s, (x, t) ∈ U :=
  (continuous_id.prodMk continuous_const).continuousAt.preimage_mem_nhds (hU.mem_nhds h)

theorem near_t {U : Set (ℝ × ℝ)} (hU : IsOpen U) {s t : ℝ} (h : (s, t) ∈ U) : ∀ᶠ x in 𝓝 t, (s, x) ∈ U :=
  (continuous_const.prodMk continuous_id).continuousAt.preimage_mem_nhds (hU.mem_nhds h)

theorem contDiffAt_of {U : Set (ℝ × ℝ)} {g : ℝ → ℝ → ℝ} (hU : IsOpen U) (hg : SmoothOn U g) {s t : ℝ}
    (h : (s, t) ∈ U) : ContDiffAt ℝ ∞ (U2 g) (s, t) :=
  hg.contDiffAt (hU.mem_nhds h)

theorem line_s {F : ℝ × ℝ → ℝ} {s t : ℝ} (hF : DifferentiableAt ℝ F (s, t)) :
    HasDerivAt (fun x => F (x, t)) (fderiv ℝ F (s, t) (1, 0)) s :=
  hF.hasFDerivAt.comp_hasDerivAt s ((hasDerivAt_id' s).prodMk (hasDerivAt_const s t))

theorem line_t {F : ℝ × ℝ → ℝ} {s t : ℝ} (hF : DifferentiableAt ℝ F (s, t)) :
    HasDerivAt (fun x => F (s, x)) (fderiv ℝ F (s, t) (0, 1)) t :=
  hF.hasFDerivAt.comp_hasDerivAt t ((hasDerivAt_const t s).prodMk (hasDerivAt_id' t))

theorem has_ps {U : Set (ℝ × ℝ)} {g : ℝ → ℝ → ℝ} (hU : IsOpen U) (hg : SmoothOn U g) {s t : ℝ} (h : (s, t) ∈ U) :
    HasDerivAt (fun x => g x t) (ps g s t) s := by
  have d := line_s ((contDiffAt_of hU hg h).differentiableAt (by simp))
  rw [show ps g s t = fderiv ℝ (U2 g) (s, t) (1, 0) from d.deriv]
  exact d

theorem has_pt {U : Set (ℝ × ℝ)} {g : ℝ → ℝ → ℝ} (hU : IsOpen U) (hg : SmoothOn U g) {s t : ℝ} (h : (s, t) ∈ U) :
    HasDerivAt (fun x => g s x) (pt g s t) t := by
  have d := line_t ((contDiffAt_of hU hg h).differentiableAt (by simp))
  rw [show pt g s t = fderiv ℝ (U2 g) (s, t) (0, 1) from d.deriv]
  exact d

theorem smooth_pt {U : Set (ℝ × ℝ)} {g : ℝ → ℝ → ℝ} (hU : IsOpen U) (hg : SmoothOn U g) : SmoothOn U (pt g) := by
  have hd : ContDiffOn ℝ ∞ (fun p => fderiv ℝ (U2 g) p ((0 : ℝ), (1 : ℝ))) U :=
    (hg.fderiv_of_isOpen hU (by simp)).clm_apply contDiffOn_const
  refine hd.congr fun p hp => ?_
  exact (line_t (s := p.1) (t := p.2) ((contDiffAt_of hU hg hp).differentiableAt (by simp))).deriv

theorem smooth_ps {U : Set (ℝ × ℝ)} {g : ℝ → ℝ → ℝ} (hU : IsOpen U) (hg : SmoothOn U g) : SmoothOn U (ps g) := by
  have hd : ContDiffOn ℝ ∞ (fun p => fderiv ℝ (U2 g) p ((1 : ℝ), (0 : ℝ))) U :=
    (hg.fderiv_of_isOpen hU (by simp)).clm_apply contDiffOn_const
  refine hd.congr fun p hp => ?_
  exact (line_s (s := p.1) (t := p.2) ((contDiffAt_of hU hg hp).differentiableAt (by simp))).deriv

/-- Schwarz's theorem for the partial derivatives: ∂_s∂_t g = ∂_t∂_s g on U for g smooth on U. -/
theorem comm {U : Set (ℝ × ℝ)} {g : ℝ → ℝ → ℝ} (hU : IsOpen U) (hg : SmoothOn U g) {s t : ℝ} (h : (s, t) ∈ U) :
    ps (pt g) s t = pt (ps g) s t := by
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

theorem pt_of_eq {U : Set (ℝ × ℝ)} (hU : IsOpen U) {g : ℝ → ℝ → ℝ} {e : ℝ → ℝ} {s t v : ℝ} (h : (s, t) ∈ U)
    (hd : HasDerivAt e v t) (heq : ∀ x, (s, x) ∈ U → g s x = e x) : pt g s t = v :=
  (hd.congr_of_eventuallyEq (by filter_upwards [near_t hU h] with x hx using heq x hx)).deriv

theorem ps_of_eq {U : Set (ℝ × ℝ)} (hU : IsOpen U) {g : ℝ → ℝ → ℝ} {e : ℝ → ℝ} {s t v : ℝ} (h : (s, t) ∈ U)
    (hd : HasDerivAt e v s) (heq : ∀ x, (x, t) ∈ U → g x t = e x) : ps g s t = v :=
  (hd.congr_of_eventuallyEq (by filter_upwards [near_s hU h] with x hx using heq x hx)).deriv

theorem pt_congr {U : Set (ℝ × ℝ)} (hU : IsOpen U) {f g : ℝ → ℝ → ℝ} {s t : ℝ} (h : (s, t) ∈ U)
    (heq : ∀ x, (s, x) ∈ U → f s x = g s x) : pt f s t = pt g s t :=
  Filter.EventuallyEq.deriv_eq (by filter_upwards [near_t hU h] with x hx using heq x hx)

theorem pt_zero : pt (fun _ _ => (0 : ℝ)) = fun _ _ => 0 := by
  funext s t; simp [pt]

theorem ps_zero : ps (fun _ _ => (0 : ℝ)) = fun _ _ => 0 := by
  funext s t; simp [ps]

/-! ## The jets and the stored forcings -/

/-- The t-jets at a point: P_k = ∂_t^kΦ (k = 1, …, 4) and C_k = ∂_t^k c (k = 0, …, 3). -/
structure Jet where
  P1 : ℝ
  P2 : ℝ
  P3 : ℝ
  P4 : ℝ
  C0 : ℝ
  C1 : ℝ
  C2 : ℝ
  C3 : ℝ

/-- The jets of the fields c and Φ at (s, t). -/
def jet (c Φ : ℝ → ℝ → ℝ) (s t : ℝ) : Jet :=
  ⟨pt Φ s t, pt (pt Φ) s t, pt (pt (pt Φ)) s t, pt (pt (pt (pt Φ))) s t, c s t, pt c s t, pt (pt c) s t,
    pt (pt (pt c)) s t⟩

/-- F̃⁽²⁾[W], `l2.W` of data/l2_c2_forcing.json. -/
def F2W : Jet → ℝ
  | ⟨P1, P2, P3, P4, C0, C1, C2, C3⟩ =>
    -2*(5*C0^3*P1^2*P2 - C0^3*P4 - 5*C0^2*C1*P1^3 + 6*C0^2*C1*P3 + 4*C0^2*C2*P2 + C0^2*C3*P1 - 15*C0*C1^2*P2
      - 10*C0*C1*C2*P1 + 15*C1^3*P1)/C0^7

/-- F̃⁽²⁾[E^t_t], `l2.Ett`. -/
def F2E : Jet → ℝ
  | ⟨P1, P2, P3, _, C0, C1, C2, _⟩ =>
    2*(2*C0^2*P1^4 - C0^2*P1*P3 + C0^2*P2^2 + C0*C1*P1*P2 + C0*C2*P1^2 - 2*C1^2*P1^2)/C0^6

/-- F̃⁽⁰⁾[W], `l0.W`. -/
def F0W : Jet → ℝ
  | ⟨P1, P2, P3, P4, C0, C1, C2, C3⟩ =>
    2*(3*C0^3*P1^2*P2 - C0^3*P4 - 3*C0^2*C1*P1^3 + 6*C0^2*C1*P3 + 4*C0^2*C2*P2 + C0^2*C3*P1 - 15*C0*C1^2*P2
      - 10*C0*C1*C2*P1 + 15*C1^3*P1)/C0^7

/-- F̃⁽⁰⁾[E^t_t], `l0.Ett`. -/
def F0E : Jet → ℝ
  | ⟨P1, P2, P3, _, C0, C1, C2, _⟩ =>
    -2*(2*C0^2*P1^4 - 2*C0^2*P1*P3 + C0^2*P2^2 + 4*C0*C1*P1*P2 + 2*C0*C2*P1^2 - 5*C1^2*P1^2)/C0^6

/-- G[W], `G.W`. -/
def GW : Jet → ℝ
  | ⟨P1, P2, _, _, C0, C1, _, _⟩ => -4*P1^2*(C0*P2 - C1*P1)/C0^5

/-- G[E^t_t], `G.Ett`. -/
def GE : Jet → ℝ
  | ⟨P1, P2, P3, _, C0, C1, C2, _⟩ => 2*P1*(C0^2*P3 - 3*C0*C1*P2 - C0*C2*P1 + 3*C1^2*P1)/C0^6

/-- The stored sum, W row: F̃⁽²⁾ + F̃⁽⁰⁾ = G as rational functions of the jets. -/
theorem sum_W_jet (j : Jet) (h : j.C0 ≠ 0) : F2W j + F0W j = GW j := by
  obtain ⟨P1, P2, P3, P4, C0, C1, C2, C3⟩ := j
  simp only at h
  simp only [F2W, F0W, GW]
  field_simp
  ring

/-- The stored sum, E^t_t row. -/
theorem sum_E_jet (j : Jet) (h : j.C0 ≠ 0) : F2E j + F0E j = GE j := by
  obtain ⟨P1, P2, P3, P4, C0, C1, C2, C3⟩ := j
  simp only at h
  simp only [F2E, F0E, GE]
  field_simp
  ring

/-! ## The leading background and its s-derivatives in the jets -/

/-- The leading background on the open set U (l2_mode.rhs at κ = 1): c and Φ smooth, c ≠ 0,
c_s = Φ_t²/c and Φ_s = c⁻¹(c⁻¹Φ_t)_t. -/
structure Background (U : Set (ℝ × ℝ)) (c Φ : ℝ → ℝ → ℝ) : Prop where
  isOpen : IsOpen U
  smooth_c : SmoothOn U c
  smooth_Φ : SmoothOn U Φ
  c_ne : ∀ s t, (s, t) ∈ U → c s t ≠ 0
  eq_c : ∀ s t, (s, t) ∈ U → ps c s t = pt Φ s t ^ 2 / c s t
  eq_Φ : ∀ s t, (s, t) ∈ U → ps Φ s t = pt (fun s t => pt Φ s t / c s t) s t / c s t

/-- Φ_s in the jets. -/
def phiS : Jet → ℝ
  | ⟨P1, P2, _, _, C0, C1, _, _⟩ => (C0*P2 - C1*P1)/C0^3

/-- Φ_st in the jets. -/
def phiST : Jet → ℝ
  | ⟨P1, P2, P3, _, C0, C1, C2, _⟩ => (C0^2*P3 - 3*C0*C1*P2 - C0*C2*P1 + 3*C1^2*P1)/C0^4

/-- Φ_stt in the jets. -/
def phiSTT : Jet → ℝ
  | ⟨P1, P2, P3, P4, C0, C1, C2, C3⟩ =>
    (C0^3*P4 - 5*C0^2*C1*P3 - 4*C0^2*C2*P2 - C0^2*C3*P1 + 12*C0*C1^2*P2 + 9*C0*C1*C2*P1 - 12*C1^3*P1)/C0^5

/-- Φ_ss in the jets. -/
def phiSS : Jet → ℝ
  | ⟨P1, P2, P3, P4, C0, C1, C2, C3⟩ =>
    -(4*C0^3*P1^2*P2 - C0^3*P4 - 4*C0^2*C1*P1^3 + 6*C0^2*C1*P3 + 4*C0^2*C2*P2 + C0^2*C3*P1 - 15*C0*C1^2*P2
      - 10*C0*C1*C2*P1 + 15*C1^3*P1)/C0^7

/-- c_s in the jets. -/
def cS : Jet → ℝ
  | ⟨P1, _, _, _, C0, _, _, _⟩ => P1^2/C0

/-- c_st in the jets. -/
def cST : Jet → ℝ
  | ⟨P1, P2, _, _, C0, C1, _, _⟩ => P1*(2*C0*P2 - C1*P1)/C0^2

/-- c_ss in the jets. -/
def cSS : Jet → ℝ
  | ⟨P1, P2, P3, _, C0, C1, C2, _⟩ => -P1*(C0^2*P1^3 - 2*C0^2*P3 + 6*C0*C1*P2 + 2*C0*C2*P1 - 6*C1^2*P1)/C0^5

section OnShell

variable {U : Set (ℝ × ℝ)} {c Φ : ℝ → ℝ → ℝ} (B : Background U c Φ) {s t : ℝ}

include B

theorem phi_s (h : (s, t) ∈ U) : ps Φ s t = phiS (jet c Φ s t) := by
  have hc := B.c_ne s t h
  have d := (has_pt B.isOpen (smooth_pt B.isOpen B.smooth_Φ) h).fun_div (has_pt B.isOpen B.smooth_c h) hc
  have e : pt (fun s t => pt Φ s t / c s t) s t = _ := d.deriv
  rw [B.eq_Φ s t h, e]
  simp only [phiS, jet]
  field_simp

theorem c_s (h : (s, t) ∈ U) : ps c s t = cS (jet c Φ s t) := B.eq_c s t h

theorem phi_st (h : (s, t) ∈ U) : pt (ps Φ) s t = phiST (jet c Φ s t) := by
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

theorem phi_stt (h : (s, t) ∈ U) : pt (pt (ps Φ)) s t = phiSTT (jet c Φ s t) := by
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

theorem c_st (h : (s, t) ∈ U) : pt (ps c) s t = cST (jet c Φ s t) := by
  have hU := B.isOpen
  have hc := B.c_ne s t h
  have d0 := has_pt hU B.smooth_c h
  have p1 := has_pt hU (smooth_pt hU B.smooth_Φ) h
  rw [pt_of_eq hU h ((p1.fun_pow 2).fun_div d0 hc) (fun x hx => B.eq_c s x hx)]
  simp only [cST, jet]
  field_simp
  ring

/-- ∂_s Φ_t = Φ_st (Schwarz). -/
theorem ps_P1 (h : (s, t) ∈ U) : ps (pt Φ) s t = phiST (jet c Φ s t) := by
  rw [comm B.isOpen B.smooth_Φ h, phi_st B h]

/-- ∂_s c_t = c_st (Schwarz). -/
theorem ps_C1 (h : (s, t) ∈ U) : ps (pt c) s t = cST (jet c Φ s t) := by
  rw [comm B.isOpen B.smooth_c h, c_st B h]

/-- ∂_s Φ_tt = Φ_stt (Schwarz, twice). -/
theorem ps_P2 (h : (s, t) ∈ U) : ps (pt (pt Φ)) s t = phiSTT (jet c Φ s t) := by
  have hU := B.isOpen
  rw [comm hU (smooth_pt hU B.smooth_Φ) h, pt_congr hU h (fun x hx => comm hU B.smooth_Φ hx), phi_stt B h]

theorem phi_ss (h : (s, t) ∈ U) : ps (ps Φ) s t = phiSS (jet c Φ s t) := by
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

theorem c_ss (h : (s, t) ∈ U) : ps (ps c) s t = cSS (jet c Φ s t) := by
  have hU := B.isOpen
  have hc := B.c_ne s t h
  have e0 := has_ps hU B.smooth_c h
  have q1 := has_ps hU (smooth_pt hU B.smooth_Φ) h
  rw [ps_of_eq hU h ((q1.fun_pow 2).fun_div e0 hc) (fun x hx => B.eq_c x t hx), c_s B h, ps_P1 B h]
  simp only [cSS, phiST, cS, jet]
  field_simp
  ring

/-! ## The identity -/

/-- **Row 23, W.** F̃⁽²⁾[W] + F̃⁽⁰⁾[W] = 𝓛₀[(0, Φ_s)] in the W row, on the leading background. -/
theorem sum_W (h : (s, t) ∈ U) :
    F2W (jet c Φ s t) + F0W (jet c Φ s t) = W0 c Φ (fun _ _ => 0) (ps Φ) (fun _ _ => 0) (fun _ _ => 0) s t := by
  have hc := B.c_ne s t h
  simp only [W0, pt_zero]
  rw [phi_ss B h, phi_stt B h, phi_st B h]
  simp only [F2W, F0W, phiSS, phiSTT, phiST, jet]
  field_simp
  ring

/-- **Row 23, E^t_t.** F̃⁽²⁾[E^t_t] + F̃⁽⁰⁾[E^t_t] = 𝓛₀[(0, Φ_s)] in the E^t_t row (κ = 1). -/
theorem sum_E (h : (s, t) ∈ U) :
    F2E (jet c Φ s t) + F0E (jet c Φ s t) = E0 1 c Φ (fun _ _ => 0) (ps Φ) (fun _ _ => 0) (fun _ _ => 0) s t := by
  have hc := B.c_ne s t h
  simp only [E0, pt_zero, ps_zero]
  rw [phi_st B h]
  simp only [F2E, F0E, phiST, jet]
  field_simp
  ring

/-- The W row of 𝓛₀[(0, Φ_s)] is −4c_sΦ_s/c (L2_MODE.md §9.2). -/
theorem G_W (h : (s, t) ∈ U) :
    W0 c Φ (fun _ _ => 0) (ps Φ) (fun _ _ => 0) (fun _ _ => 0) s t = -4 * ps c s t * ps Φ s t / c s t := by
  have hc := B.c_ne s t h
  rw [← sum_W B h, sum_W_jet _ hc, c_s B h, phi_s B h]
  simp only [GW, cS, phiS, jet]
  field_simp

/-- The E^t_t row of 𝓛₀[(0, Φ_s)] is 2Φ_tΦ_ts/c² (L2_MODE.md §9.2). -/
theorem G_E (h : (s, t) ∈ U) :
    E0 1 c Φ (fun _ _ => 0) (ps Φ) (fun _ _ => 0) (fun _ _ => 0) s t = 2 * pt Φ s t * ps (pt Φ) s t / c s t ^ 2 := by
  simp only [E0, pt_zero, ps_zero]
  rw [comm B.isOpen B.smooth_Φ h]
  ring

/-- The stored G is 𝓛₀[(0, Φ_s)] on the leading background, W row. -/
theorem GW_eq (h : (s, t) ∈ U) :
    GW (jet c Φ s t) = W0 c Φ (fun _ _ => 0) (ps Φ) (fun _ _ => 0) (fun _ _ => 0) s t := by
  rw [← sum_W B h, sum_W_jet _ (B.c_ne s t h)]

/-- The stored G is 𝓛₀[(0, Φ_s)] on the leading background, E^t_t row. -/
theorem GE_eq (h : (s, t) ∈ U) :
    GE (jet c Φ s t) = E0 1 c Φ (fun _ _ => 0) (ps Φ) (fun _ _ => 0) (fun _ _ => 0) s t := by
  rw [← sum_E B h, sum_E_jet _ (B.c_ne s t h)]

/-! ## The s-translation and its lapse half (L2_C2_REVIEW finding 3) -/

/-- 𝓛₀[(c_s, Φ_s)] = 0 in the W row: the s-translation solves the ℓ = 0 problem. -/
theorem translation_W (h : (s, t) ∈ U) :
    W0 c Φ (ps c) (ps Φ) (fun _ _ => 0) (fun _ _ => 0) s t = 0 := by
  have hc := B.c_ne s t h
  simp only [W0, pt_zero]
  rw [phi_ss B h, phi_stt B h, c_st B h, phi_st B h, c_s B h]
  simp only [phiSS, phiSTT, cST, phiST, cS, jet]
  field_simp
  ring

/-- 𝓛₀[(c_s, Φ_s)] = 0 in the E^t_t row. -/
theorem translation_E (h : (s, t) ∈ U) :
    E0 1 c Φ (ps c) (ps Φ) (fun _ _ => 0) (fun _ _ => 0) s t = 0 := by
  have hc := B.c_ne s t h
  simp only [E0, pt_zero]
  rw [c_ss B h, phi_st B h, c_s B h]
  simp only [cSS, phiST, cS, jet]
  field_simp
  ring

/-- The lapse half: 𝓛₀[(c_s, 0)] = −(F̃⁽²⁾ + F̃⁽⁰⁾) in the W row, so (c_s, 0) in place of (0, Φ_s) leaves twice
the right-hand side (L2_MODE.md §9.2's control). -/
theorem lapse_W (h : (s, t) ∈ U) :
    W0 c Φ (ps c) (fun _ _ => 0) (fun _ _ => 0) (fun _ _ => 0) s t = -(F2W (jet c Φ s t) + F0W (jet c Φ s t)) := by
  have hc := B.c_ne s t h
  simp only [W0, pt_zero, ps_zero]
  rw [c_st B h, c_s B h]
  simp only [F2W, F0W, cST, cS, jet]
  field_simp
  ring

/-- The lapse half in the E^t_t row. -/
theorem lapse_E (h : (s, t) ∈ U) :
    E0 1 c Φ (ps c) (fun _ _ => 0) (fun _ _ => 0) (fun _ _ => 0) s t = -(F2E (jet c Φ s t) + F0E (jet c Φ s t)) := by
  have hc := B.c_ne s t h
  simp only [E0, pt_zero]
  rw [c_ss B h, c_s B h]
  simp only [F2E, F0E, cSS, cS, jet]
  field_simp
  ring

/-! ## The heat-variable forms (L2_C2_REVIEW finding 2) -/

/-- FIRST_ORDER.md's heat variable Y = 2Φ_t/c. -/
def Yh (c Φ : ℝ → ℝ → ℝ) : ℝ → ℝ → ℝ := fun s t => 2 * pt Φ s t / c s t

/-- FIRST_ORDER.md's heat variable S = 2Φ_s. -/
def Sh (Φ : ℝ → ℝ → ℝ) : ℝ → ℝ → ℝ := fun s t => 2 * ps Φ s t

/-- Y_s in the jets. -/
def YS : Jet → ℝ
  | ⟨P1, P2, P3, _, C0, C1, C2, _⟩ => -2*(C0^2*P1^3 - C0^2*P3 + 3*C0*C1*P2 + C0*C2*P1 - 3*C1^2*P1)/C0^5

theorem Y_s (h : (s, t) ∈ U) : ps (Yh c Φ) s t = YS (jet c Φ s t) := by
  have hU := B.isOpen
  have hc := B.c_ne s t h
  have k := ((has_ps hU (smooth_pt hU B.smooth_Φ) h).const_mul 2).fun_div (has_ps hU B.smooth_c h) hc
  have e : ps (Yh c Φ) s t = _ := k.deriv
  rw [e, c_s B h, ps_P1 B h]
  simp only [YS, phiST, cS, jet]
  field_simp
  ring

omit B in
theorem S_s : ps (Sh Φ) s t = 2 * ps (ps Φ) s t := by
  show deriv (fun x => 2 * ps Φ x t) s = _
  rw [deriv_const_mul_field']
  rfl

/-- F̃⁽²⁾[W] = S_s − ¼Y²S. -/
theorem F2W_heat (h : (s, t) ∈ U) : F2W (jet c Φ s t) = ps (Sh Φ) s t - Yh c Φ s t ^ 2 * Sh Φ s t / 4 := by
  have hc := B.c_ne s t h
  rw [S_s, phi_ss B h]
  simp only [Yh, Sh]
  rw [phi_s B h]
  simp only [F2W, phiSS, phiS, jet]
  field_simp
  ring

/-- F̃⁽⁰⁾[W] = −S_s − ¼Y²S. -/
theorem F0W_heat (h : (s, t) ∈ U) : F0W (jet c Φ s t) = -ps (Sh Φ) s t - Yh c Φ s t ^ 2 * Sh Φ s t / 4 := by
  have hc := B.c_ne s t h
  rw [S_s, phi_ss B h]
  simp only [Yh, Sh]
  rw [phi_s B h]
  simp only [F0W, phiSS, phiS, jet]
  field_simp
  ring

/-- F̃⁽²⁾[E^t_t] = ½S² − ½YY_s + ⅛Y⁴. -/
theorem F2E_heat (h : (s, t) ∈ U) :
    F2E (jet c Φ s t) = Sh Φ s t ^ 2 / 2 - Yh c Φ s t * ps (Yh c Φ) s t / 2 + Yh c Φ s t ^ 4 / 8 := by
  have hc := B.c_ne s t h
  rw [Y_s B h]
  simp only [Yh, Sh]
  rw [phi_s B h]
  simp only [F2E, YS, phiS, jet]
  field_simp
  ring

/-- F̃⁽⁰⁾[E^t_t] = −½S² + YY_s. -/
theorem F0E_heat (h : (s, t) ∈ U) :
    F0E (jet c Φ s t) = -(Sh Φ s t ^ 2 / 2) + Yh c Φ s t * ps (Yh c Φ) s t := by
  have hc := B.c_ne s t h
  rw [Y_s B h]
  simp only [Yh, Sh]
  rw [phi_s B h]
  simp only [F0E, YS, phiS, jet]
  field_simp
  ring

/-- 𝓛₀[(0, Φ_s)] = −½Y²S in the W row. -/
theorem G_W_heat (h : (s, t) ∈ U) :
    W0 c Φ (fun _ _ => 0) (ps Φ) (fun _ _ => 0) (fun _ _ => 0) s t = -(Yh c Φ s t ^ 2 * Sh Φ s t / 2) := by
  rw [← sum_W B h, F2W_heat B h, F0W_heat B h]
  ring

/-- 𝓛₀[(0, Φ_s)] = ½YY_s + ⅛Y⁴ in the E^t_t row. -/
theorem G_E_heat (h : (s, t) ∈ U) :
    E0 1 c Φ (fun _ _ => 0) (ps Φ) (fun _ _ => 0) (fun _ _ => 0) s t
      = Yh c Φ s t * ps (Yh c Φ) s t / 2 + Yh c Φ s t ^ 4 / 8 := by
  rw [← sum_E B h, F2E_heat B h, F0E_heat B h]
  ring

end OnShell

/-! ## A background with G ≠ 0, and the controls -/

/-- The travelling solution c = w^(-1/2), Φ = −½ log w, with w = 1 − 2s − 2t. -/
def cw : ℝ → ℝ → ℝ := fun s t => (√(1 - 2 * s - 2 * t))⁻¹

/-- Φ of the travelling solution. -/
def Φw : ℝ → ℝ → ℝ := fun s t => -Real.log (1 - 2 * s - 2 * t) / 2

/-- Its domain, w > 0. -/
def Uw : Set (ℝ × ℝ) := {p | 0 < 1 - 2 * p.1 - 2 * p.2}

theorem dw_s (s t : ℝ) : HasDerivAt (fun x => 1 - 2 * x - 2 * t) (-2) s :=
  ((((hasDerivAt_id' s).const_mul 2).const_sub 1).sub_const (2 * t)).congr_deriv (by ring)

theorem dw_t (s t : ℝ) : HasDerivAt (fun x => 1 - 2 * s - 2 * x) (-2) t :=
  (((hasDerivAt_id' t).const_mul 2).const_sub (1 - 2 * s)).congr_deriv (by ring)

theorem cw_ne {s t : ℝ} (hw : 0 < 1 - 2 * s - 2 * t) : cw s t ≠ 0 :=
  inv_ne_zero (Real.sqrt_pos.2 hw).ne'

theorem ps_cw {s t : ℝ} (hw : 0 < 1 - 2 * s - 2 * t) : ps cw s t = cw s t ^ 3 := by
  have r0 := (Real.sqrt_pos.2 hw).ne'
  rw [show ps cw s t = _ from (((dw_s s t).sqrt hw.ne').inv r0).deriv]
  simp only [cw]
  field_simp

theorem pt_cw {s t : ℝ} (hw : 0 < 1 - 2 * s - 2 * t) : pt cw s t = cw s t ^ 3 := by
  have r0 := (Real.sqrt_pos.2 hw).ne'
  rw [show pt cw s t = _ from (((dw_t s t).sqrt hw.ne').inv r0).deriv]
  simp only [cw]
  field_simp

theorem ps_Φw {s t : ℝ} (hw : 0 < 1 - 2 * s - 2 * t) : ps Φw s t = cw s t ^ 2 := by
  rw [show ps Φw s t = _ from (((dw_s s t).log hw.ne').fun_neg.div_const 2).deriv]
  simp only [cw]
  rw [inv_pow, Real.sq_sqrt hw.le]
  field_simp

theorem pt_Φw {s t : ℝ} (hw : 0 < 1 - 2 * s - 2 * t) : pt Φw s t = cw s t ^ 2 := by
  rw [show pt Φw s t = _ from (((dw_t s t).log hw.ne').fun_neg.div_const 2).deriv]
  simp only [cw]
  rw [inv_pow, Real.sq_sqrt hw.le]
  field_simp

/-- The travelling solution is a leading background on w > 0 (non-vacuity, with G ≠ 0 below). -/
theorem wave : Background Uw cw Φw := by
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

theorem mem0 : ((0 : ℝ), (0 : ℝ)) ∈ Uw := by
  show (0 : ℝ) < 1 - 2 * 0 - 2 * 0
  norm_num

theorem cw0 : cw 0 0 = 1 := by
  simp [cw]

/-- G[W] = −4 at (0, 0) on the travelling solution. -/
theorem wave_GW : W0 cw Φw (fun _ _ => 0) (ps Φw) (fun _ _ => 0) (fun _ _ => 0) 0 0 = -4 := by
  rw [G_W wave mem0, ps_cw mem0, ps_Φw mem0, cw0]
  norm_num

/-- G[E^t_t] = 4 at (0, 0) on the travelling solution. -/
theorem wave_GE : E0 1 cw Φw (fun _ _ => 0) (ps Φw) (fun _ _ => 0) (fun _ _ => 0) 0 0 = 4 := by
  have k := ((has_ps wave.isOpen wave.smooth_c mem0).fun_pow 2)
  rw [G_E wave mem0, pt_Φw mem0,
    ps_of_eq wave.isOpen mem0 k (fun x hx => pt_Φw (t := 0) hx), ps_cw mem0, cw0]
  norm_num

/-- **Control.** The identity with the sign of 𝓛₀[(0, Φ_s)] flipped is false (W row). -/
theorem control_sign_W : ¬ ∀ (U : Set (ℝ × ℝ)) (c Φ : ℝ → ℝ → ℝ), Background U c Φ → ∀ s t, (s, t) ∈ U →
    F2W (jet c Φ s t) + F0W (jet c Φ s t) = -W0 c Φ (fun _ _ => 0) (ps Φ) (fun _ _ => 0) (fun _ _ => 0) s t := by
  intro H
  have k := H Uw cw Φw wave 0 0 mem0
  rw [sum_W wave mem0, wave_GW] at k
  norm_num at k

/-- **Control.** The identity with the sign of 𝓛₀[(0, Φ_s)] flipped is false (E^t_t row). -/
theorem control_sign_E : ¬ ∀ (U : Set (ℝ × ℝ)) (c Φ : ℝ → ℝ → ℝ), Background U c Φ → ∀ s t, (s, t) ∈ U →
    F2E (jet c Φ s t) + F0E (jet c Φ s t) = -E0 1 c Φ (fun _ _ => 0) (ps Φ) (fun _ _ => 0) (fun _ _ => 0) s t := by
  intro H
  have k := H Uw cw Φw wave 0 0 mem0
  rw [sum_E wave mem0, wave_GE] at k
  norm_num at k

/-- **Control.** The lapse half (c_s, 0) in place of (0, Φ_s) is false (W row). -/
theorem control_lapse_W : ¬ ∀ (U : Set (ℝ × ℝ)) (c Φ : ℝ → ℝ → ℝ), Background U c Φ → ∀ s t, (s, t) ∈ U →
    F2W (jet c Φ s t) + F0W (jet c Φ s t) = W0 c Φ (ps c) (fun _ _ => 0) (fun _ _ => 0) (fun _ _ => 0) s t := by
  intro H
  have k := H Uw cw Φw wave 0 0 mem0
  rw [lapse_W wave mem0, sum_W wave mem0, wave_GW] at k
  norm_num at k

/-- **Control.** The lapse half (c_s, 0) in place of (0, Φ_s) is false (E^t_t row). -/
theorem control_lapse_E : ¬ ∀ (U : Set (ℝ × ℝ)) (c Φ : ℝ → ℝ → ℝ), Background U c Φ → ∀ s t, (s, t) ∈ U →
    F2E (jet c Φ s t) + F0E (jet c Φ s t) = E0 1 c Φ (ps c) (fun _ _ => 0) (fun _ _ => 0) (fun _ _ => 0) s t := by
  intro H
  have k := H Uw cw Φw wave 0 0 mem0
  rw [lapse_E wave mem0, sum_E wave mem0, wave_GE] at k
  norm_num at k

end

end DSS.L2Forcing
