import Mathlib
import DSS.EchoFreeCenter
import DSS.EchoFreeAlgebra
import DSS.EchoFreeCone

/-!
# Theorem 1 of notes/NEW_MATH.md, step 1: the center's solution starts in the cone and reaches y = 1
(proof/FORMAL.md rows 67 and 68; #1329)

`DSS/EchoFreeCenter.lean` gives the center's solution for real n > 1 and the datum a (β = a, Q = 2a²,
N = n/(2 (1 − 2a²)), κ = 2a²/(1 − 2a²) = 2N/n − 1). Here it is put into the variables of `DSS/EchoFreeCone.lean`,
y = c/x and χ = 1 − ψ with ψ = W p/β, W = c/x − 1 (`yc`, `chic`).

* `chic_eq`: χ = x E(x) with E(x) = (A₁ − B₁ − c S₂)/(2a), where p = x A₁, m = x B₁ and A₁ + B₁ = x S₂ (the series
  shifted down, `sh`, `ev_sh`); it uses β = a (`center_beta`). `coeff_two`: p₂ = m₂ = a/(n + 1), from the recursion at
  k = 0. `Ec_zero`: E(0) = n/(n + 1).
* `center_start`: for a > 0 there is x₁ > 0 such that for 0 < x ≤ x₁: x < c(x), 0 < χ, y χ < 1 (the limit of y χ is
  n/(n + 1) < 1) and g = 2 (y − 1) χ − (1 − χ)² > 0 (the limit of g is (n − 1)/(n + 1)); g > 0 is (S4), ψ² < 2 w (1 − ψ).
* `center_curve_ode`: along the center's curve, dχ/dx = `fld κ N y χ` · dy/dx (from `S3_fields`, with β = a).
* `S4_invariant_Ioc`: on the plane flow, g > 0 at y = b and 0 < χ, y χ < 1 on (1, b] keep g > 0 down to y = 1, when
  1 + κ < 2N (`gg_transversal`: at g = 0, d g/dy = 2χ + 2 fld (y − χ) < 0; with κ = 2N/n − 1 the condition is n > 1).
  So (S4) is proved in the plane and `q_pos` of the cone file is not needed: q W (W + 2) = 2β² g (`S4a`), `center_q_pos`.
* `center_reaches_cone`: for n > 1 and N > n/2, with a² = (2N − n)/(4N) (`aof_spec`), there is x₁ > 0 such that the center's
  curve (0 < x ≤ x₁) has 1 < y, 0 < χ, y χ < 1, g > 0, P = p² + m² > 0, q > 0 and solves the plane system, and the
  solution of the plane system through its end point (y, χ)(x₁) exists on all of (1, y(x₁)] (`cone_exists_Ioc`; it is
  the continuation by `cone_unique`), stays in 0 < χ, y χ < 1 with g > 0, and ψ = 1 − χ → 0 as w → 0
  (`psi_tendsto`). All hypotheses of `DSS/EchoFreeCone.lean` are therefore proved for the center's solution.
* `center_unique`: sums of series with positive radius that solve E1–E4 on (0, ρ) with b₀ = c₀ = 1, p₁ = a are the
  built series (`eq_zero_of_ev_zero`: a series with sum 0 on (0, ρ) is 0; `sol_of_eqs`; `centre_unique`).

What the continuation means: the center's curve covers y ≥ y(x₁); the plane solution from its end point is the
continuation. No parametrization of the continuation by x is built (the point x = x(y) of the cone, where x is
analytic, is not used).

Not in Lean: that E1–E4 are the Einstein–scalar equations. Controls: none; `review/check_leancenter.py` integrates the
plane system by RK4 from the series' start and compares it with the series' curve at larger x (`--mutate=ode_sign`,
`kappa`, `cone`).
-/

namespace DSS.EchoFreeStart

open Set Filter Topology PowerSeries DSS.EchoFreeCenter DSS.CentreSeries DSS.EchoFreeCone
open scoped PowerSeries

noncomputable section


/-- g = 2 (y − 1) χ − (1 − χ)²: g > 0 is (S4), ψ² < 2 w (1 − ψ), with y = 1 + w, χ = 1 − ψ. -/
def gg (y χ : ℝ) : ℝ := 2 * (y - 1) * χ - (1 - χ) ^ 2

theorem gg_transversal {κ N y χ : ℝ} (hκ : 0 ≤ κ) (hκN : 1 + κ < 2 * N) (hy : 1 < y)
    (h0 : 0 < χ) (h1 : y * χ < 1) (hg : gg y χ = 0) :
    2 * χ + 2 * fld κ N y χ * (y - χ) < 0 := by
  have hbr := br_pos hκ hy χ
  have hy2 : y * (2 * χ) = 1 + χ ^ 2 := by unfold gg at hg; nlinarith
  have hχ1 : χ < 1 := by nlinarith
  have hq : 0 < 1 - χ ^ 2 := by nlinarith
  have e1 : br κ y χ * (4 * χ ^ 2) = (1 + κ) * (1 - χ ^ 2) ^ 2 := by
    calc br κ y χ * (4 * χ ^ 2) = (y * (2 * χ)) ^ 2 - 4 * χ ^ 2 + κ * ((y * (2 * χ)) - 2 * χ ^ 2) ^ 2 := by
          unfold br; ring
      _ = _ := by rw [hy2]; ring
  have e2 : (1 - y * χ) * (y * (2 * χ) - 2 * χ ^ 2) = (1 - χ ^ 2) ^ 2 / 2 := by
    have : 1 - y * χ = (1 - χ ^ 2) / 2 := by nlinarith
    rw [this, hy2]; ring
  unfold fld
  have h3 : 0 < br κ y χ := hbr
  have key : 2 * χ * br κ y χ < 4 * N * ((1 - y * χ) * (y - χ)) := by
    have hχ0 : 0 < 2 * χ := by linarith
    have : 2 * χ * (2 * χ * br κ y χ) < 2 * χ * (4 * N * ((1 - y * χ) * (y - χ))) := by
      have l : 2 * χ * (2 * χ * br κ y χ) = (1 + κ) * (1 - χ ^ 2) ^ 2 := by rw [← e1]; ring
      have r : 2 * χ * (4 * N * ((1 - y * χ) * (y - χ))) = 4 * N * ((1 - y * χ) * (y * (2 * χ) - 2 * χ ^ 2)) := by
        ring
      rw [l, r, e2]
      have : 0 < (1 - χ ^ 2) ^ 2 := by positivity
      nlinarith
    nlinarith
  have : 2 * χ + 2 * (-2 * N * (1 - y * χ) / br κ y χ) * (y - χ) =
      (2 * χ * br κ y χ - 4 * N * ((1 - y * χ) * (y - χ))) / br κ y χ := by
    field_simp
    ring
  rw [this]
  exact div_neg_of_neg_of_pos (by linarith) h3

/-- **(S4) is invariant.** With 0 < χ, y χ < 1 on (1, b], 1 + κ < 2N and g(b) > 0, g > 0 on all of (1, b]. -/
theorem S4_invariant_Ioc {κ N b : ℝ} {χ : ℝ → ℝ} (hκ : 0 ≤ κ) (hκN : 1 + κ < 2 * N)
    (hf : ∀ y ∈ Ioc 1 b, HasDerivWithinAt χ (fld κ N y (χ y)) (Ioc 1 b) y)
    (hcone : ∀ y ∈ Ioc 1 b, 0 < χ y ∧ y * χ y < 1) (hb : 0 < gg b (χ b)) :
    ∀ y ∈ Ioc 1 b, 0 < gg y (χ y) := by
  intro y hy
  have hbI : b ∈ Ioc 1 b := ⟨by linarith [hy.1, hy.2], le_rfl⟩
  have hsub : Icc y b ⊆ Ioc 1 b := fun z hz => ⟨lt_of_lt_of_le hy.1 hz.1, hz.2⟩
  have h := pos_of_transversal (f := fun z => gg z (χ z))
    (f' := fun z => 2 * χ z + 2 * fld κ N z (χ z) * (z - χ z)) (a := y) (b := b)
    (fun z hz => by
      have hd := (hf z (hsub hz)).mono hsub
      have h1 := ((hasDerivWithinAt_id z (Icc y b)).sub_const 1).const_mul 2
      have h2 := h1.mul hd
      have h3 := ((hasDerivWithinAt_const z (Icc y b) (1 : ℝ)).sub hd).pow 2
      have h4 := h2.sub h3
      unfold gg
      refine h4.congr_deriv ?_
      simp only [id, Pi.sub_apply]
      ring)
    hb (fun z hz hzero => by
      have hz1 : 1 < z := lt_of_lt_of_le hy.1 hz.1
      exact gg_transversal hκ hκN hz1 (hcone z (hsub hz)).1 (hcone z (hsub hz)).2 hzero)
  exact h y ⟨le_rfl, hy.2⟩



/-- The series shifted down by one order: (f − f₀)/X. -/
def sh (f : ℝ⟦X⟧) : ℝ⟦X⟧ := PowerSeries.mk fun i => coeff (i + 1) f

theorem coeff_sh (f : ℝ⟦X⟧) (i : ℕ) : coeff i (sh f) = coeff (i + 1) f := by simp [sh]

theorem ok_sh_of {ρ : ℝ} {f : ℝ⟦X⟧} (hf : Ok ρ f) : Ok ρ (sh f) := by
  intro r h0 h1
  rcases h0.eq_or_lt with rfl | hr
  · refine summable_of_ne_finset_zero (s := {0}) fun i hi => ?_
    have : i ≠ 0 := by simpa using hi
    simp [zero_pow this]
  · have := (summable_nat_add_iff 1).mpr (hf r h0 h1)
    refine (this.mul_left (1 / r)).congr fun i => ?_
    rw [coeff_sh, pow_succ]
    field_simp

theorem ev_sh {ρ : ℝ} {f : ℝ⟦X⟧} (hf : Ok ρ f) {x : ℝ} (hx : |x| < ρ) :
    ev f x = coeff 0 f + x * ev (sh f) x := by
  unfold ev
  rw [(hf.summable hx).tsum_eq_zero_add, ← tsum_mul_left]
  simp only [pow_zero, mul_one]
  congr 1
  refine tsum_congr fun i => ?_
  rw [coeff_sh]; ring

theorem ev_zero (f : ℝ⟦X⟧) : ev f 0 = coeff 0 f := by
  unfold ev
  rw [tsum_eq_single 0]
  · simp
  · intro i hi; simp [hi]

theorem sh_add (f g : ℝ⟦X⟧) : sh (f + g) = sh f + sh g := by
  ext i; simp [coeff_sh]

/-- The coefficients of order 2 of the centre series at k = 0: p₂ = m₂ = a/(n + 1). -/
theorem coeff_two {n a : ℝ} (hn : 1 < n) :
    coeff 2 (pS n a) = a / (n + 1) ∧ coeff 2 (mS n a) = a / (n + 1) := by
  obtain ⟨b0, c0, p0, m0⟩ := coeff_zero_built n a
  obtain ⟨b1, c1, p1, m1⟩ := coeff_one_built n a
  have hn1 : n + 1 ≠ 0 := by linarith
  have hn2 : -1 - n ≠ 0 := by intro h; linarith
  have hG1 : coeff 1 (Gs n (bS n a) (cS n a)) = 0 := by
    unfold Gs
    rw [coeff_C_mul, DSS.CentreSeries.coeff_one_mul, map_sub, map_sub, b1, b0, c0, coeff_one, coeff_one]
    simp
  have v := (built_vals n a 0).2.2
  rw [zero_add] at v
  have hdt : dt n 0 = -(n + 1) := by rw [dt_eq]; simp
  have hR3 : R3 n 0 (bS n a) (cS n a) (pS n a) (mS n a) = -a := by
    simp [R3, mid, sumd, hG1, c1, p1, m1]
  have hR4 : R4 n 0 (bS n a) (cS n a) (pS n a) (mS n a) = a := by
    simp [R4, mid, sumd, hG1, c1, p1, m1]
  refine ⟨?_, ?_⟩
  · rw [v.1]
    unfold pval
    rw [hR3, hR4, hdt]
    unfold mD mB
    field_simp
    ring
  · rw [v.2]
    unfold mval
    rw [hR3, hR4, hdt]
    unfold mA mC
    field_simp
    ring


/-! ### The centre curve in the variables y = c/x, χ = 1 − ψ -/

/-- y = c/x along the centre solution. -/
def yc (n a x : ℝ) : ℝ := ev (cS n a) x / x

/-- χ = 1 − ψ, ψ = W p/β with β = a. -/
def chic (n a x : ℝ) : ℝ := 1 - (yc n a x - 1) * ev (pS n a) x / a

/-- The cofactor of x in χ: χ = x E(x). -/
def Ec (n a x : ℝ) : ℝ :=
  (ev (sh (pS n a)) x - ev (sh (mS n a)) x - ev (cS n a) x * ev (sh (sh (pS n a + mS n a))) x) / (2 * a)

theorem ok_sh {n a : ℝ} (hn : 1 < n) :
    Ok (rho0 n a) (sh (pS n a)) ∧ Ok (rho0 n a) (sh (mS n a)) ∧ Ok (rho0 n a) (sh (sh (pS n a + mS n a))) := by
  obtain ⟨hb, hc, hp, hm⟩ := ok_built (a := a) hn
  exact ⟨ok_sh_of hp, ok_sh_of hm, ok_sh_of (ok_sh_of (hp.add hm))⟩

theorem chic_eq {n a : ℝ} (hn : 1 < n) (ha : a ≠ 0) {x : ℝ} (hx : |x| < rho0 n a) (hx0 : x ≠ 0) :
    chic n a x = x * Ec n a x := by
  obtain ⟨hb, hc, hp, hm⟩ := ok_built (a := a) hn
  obtain ⟨hp1', hm1', hs2⟩ := ok_sh (a := a) hn
  obtain ⟨b0, c0, p0, m0⟩ := coeff_zero_built n a
  obtain ⟨b1, c1, p1, m1⟩ := coeff_one_built n a
  have hP : ev (pS n a) x = x * ev (sh (pS n a)) x := by rw [ev_sh hp hx, p0]; ring
  have hM : ev (mS n a) x = x * ev (sh (mS n a)) x := by rw [ev_sh hm hx, m0]; ring
  have hS : ev (sh (pS n a)) x + ev (sh (mS n a)) x = x * ev (sh (sh (pS n a + mS n a))) x := by
    have h1 : ev (sh (pS n a + mS n a)) x = ev (sh (pS n a)) x + ev (sh (mS n a)) x := by
      rw [sh_add, ev_add hp1' hm1' hx]
    have h2 := ev_sh (ok_sh_of (hp.add hm)) hx
    rw [← h1, h2, coeff_sh, map_add, p1, m1]; ring
  have hB := center_beta (a := a) hn hx
  rw [hP, hM] at hB
  have hB' : (ev (cS n a) x - x) * ev (sh (pS n a)) x - (ev (cS n a) x + x) * ev (sh (mS n a)) x = 2 * a := by
    have : x * ((ev (cS n a) x - x) * ev (sh (pS n a)) x - (ev (cS n a) x + x) * ev (sh (mS n a)) x) = x * (2 * a) := by
      linear_combination hB
    exact mul_left_cancel₀ hx0 this
  unfold chic Ec yc
  rw [hP]
  have e1 : (ev (cS n a) x / x - 1) * (x * ev (sh (pS n a)) x) = (ev (cS n a) x - x) * ev (sh (pS n a)) x := by
    field_simp
  rw [e1]
  have e2 : x * ((ev (sh (pS n a)) x - ev (sh (mS n a)) x - ev (cS n a) x * ev (sh (sh (pS n a + mS n a))) x) / (2 * a))
      = (x * (ev (sh (pS n a)) x - ev (sh (mS n a)) x) - ev (cS n a) x * (x * ev (sh (sh (pS n a + mS n a))) x)) / (2 * a) := by
    ring
  rw [e2, ← hS]
  field_simp
  linear_combination (-1 : ℝ) * hB'


/-! ### The start of the centre curve in the cone -/

theorem ev_continuousAt {ρ : ℝ} {f : ℝ⟦X⟧} (hf : Ok ρ f) (hρ : 0 < ρ) : ContinuousAt (ev f) 0 :=
  (hasDerivAt_ev hf (by rw [abs_zero]; exact hρ)).continuousAt

theorem Ec_zero {n a : ℝ} (hn : 1 < n) (ha : 0 < a) : Ec n a 0 = n / (n + 1) := by
  obtain ⟨b0, c0, p0, m0⟩ := coeff_zero_built n a
  obtain ⟨b1, c1, p1, m1⟩ := coeff_one_built n a
  obtain ⟨hp2, hm2⟩ := coeff_two (a := a) hn
  unfold Ec
  have e2 : coeff (0 + 1 + 1) (pS n a + mS n a) = 2 * a / (n + 1) := by
    rw [map_add]; show coeff 2 (pS n a) + coeff 2 (mS n a) = _; rw [hp2, hm2]; ring
  rw [ev_zero, ev_zero, ev_zero, ev_zero, coeff_sh, coeff_sh, coeff_sh, coeff_sh, e2, c0, p1, m1]
  have hn1 : n + 1 ≠ 0 := by linarith
  have ha0 : a ≠ 0 := ha.ne'
  field_simp
  ring

theorem Ec_continuousAt {n a : ℝ} (hn : 1 < n) : ContinuousAt (Ec n a) 0 := by
  have hρ := rho0_pos a hn
  obtain ⟨hb, hc, hp, hm⟩ := ok_built (a := a) hn
  obtain ⟨hp1', hm1', hs2⟩ := ok_sh (a := a) hn
  unfold Ec
  exact ((((ev_continuousAt hp1' hρ).sub (ev_continuousAt hm1' hρ)).sub
    ((ev_continuousAt hc hρ).mul (ev_continuousAt hs2 hρ))).div_const _)

/-- **The start in the cone.** For n > 1 and a > 0 there is x₁ > 0 such that for 0 < x ≤ x₁ the centre curve
(y, χ) = (c/x, 1 − ψ) has 1 < y, 0 < χ, y χ < 1 and (S4): ψ² < 2 w (1 − ψ). Its limits at x → 0 are χ/x → n/(n+1),
y χ → n/(n+1), g → (n − 1)/(n + 1). -/
theorem center_start {n a : ℝ} (hn : 1 < n) (ha : 0 < a) :
    ∃ x₁ : ℝ, 0 < x₁ ∧ x₁ < rho0 n a ∧ ∀ x ∈ Ioc 0 x₁,
      x < ev (cS n a) x ∧ 0 < chic n a x ∧ yc n a x * chic n a x < 1 ∧ 0 < gg (yc n a x) (chic n a x) ∧
        chic n a x = x * Ec n a x := by
  have hρ := rho0_pos a hn
  obtain ⟨hb, hc, hp, hm⟩ := ok_built (a := a) hn
  obtain ⟨b0, c0, p0, m0⟩ := coeff_zero_built n a
  have hE0 := Ec_zero hn ha
  have hEc := Ec_continuousAt (a := a) hn
  have hCc := ev_continuousAt hc hρ
  have hC0 : ev (cS n a) 0 = 1 := by rw [ev_zero, c0]
  have hnn : n / (n + 1) < 1 := by rw [div_lt_one (by linarith)]; linarith
  have hnp : 0 < n / (n + 1) := by positivity
  have e1 : ∀ᶠ x in nhds (0 : ℝ), 0 < Ec n a x :=
    (continuousAt_const : ContinuousAt (fun _ : ℝ => (0 : ℝ)) 0).eventually_lt hEc (by rw [hE0]; exact hnp)
  have e2 : ∀ᶠ x in nhds (0 : ℝ), ev (cS n a) x * Ec n a x < 1 :=
    (hCc.mul hEc).eventually_lt (continuousAt_const : ContinuousAt (fun _ : ℝ => (1 : ℝ)) 0)
      (by show ev (cS n a) 0 * Ec n a 0 < 1; rw [hC0, hE0, one_mul]; exact hnn)
  have e3 : ∀ᶠ x in nhds (0 : ℝ), 0 < 2 * (ev (cS n a) x - x) * Ec n a x - (1 - x * Ec n a x) ^ 2 := by
    have hcont : ContinuousAt (fun x => 2 * (ev (cS n a) x - x) * Ec n a x - (1 - x * Ec n a x) ^ 2) 0 := by
      have h1 : ContinuousAt (fun x : ℝ => x) 0 := continuousAt_id
      exact ((continuousAt_const.mul (hCc.sub h1)).mul hEc).sub
        ((continuousAt_const.sub (h1.mul hEc)).pow 2)
    refine (continuousAt_const : ContinuousAt (fun _ : ℝ => (0 : ℝ)) 0).eventually_lt hcont ?_
    show (0 : ℝ) < 2 * (ev (cS n a) 0 - 0) * Ec n a 0 - (1 - 0 * Ec n a 0) ^ 2
    rw [hC0, hE0]
    have : 2 * (1 - 0) * (n / (n + 1)) - (1 - 0 * (n / (n + 1))) ^ 2 = (n - 1) / (n + 1) := by field_simp; ring
    rw [this]
    exact div_pos (by linarith) (by linarith)
  have e4 : ∀ᶠ x in nhds (0 : ℝ), x < ev (cS n a) x :=
    (continuousAt_id : ContinuousAt (fun x : ℝ => x) 0).eventually_lt hCc (by simp [hC0])
  have e5 : ∀ᶠ x in nhds (0 : ℝ), |x| < rho0 n a := by
    have : Metric.ball (0 : ℝ) (rho0 n a) ∈ nhds (0 : ℝ) := Metric.ball_mem_nhds _ hρ
    filter_upwards [this] with x hx
    simpa [Metric.mem_ball, Real.dist_eq] using hx
  obtain ⟨ε, hε, hall⟩ := Metric.eventually_nhds_iff.mp (e1.and (e2.and (e3.and (e4.and e5))))
  refine ⟨ε / 2, by linarith, ?_, ?_⟩
  · have := (hall (y := ε / 2) (by rw [Real.dist_eq, sub_zero, abs_of_pos (by linarith)]; linarith)).2.2.2.2
    rw [abs_of_pos (by linarith)] at this
    exact this
  · intro x hx
    have hx0 : 0 < x := hx.1
    have hxε : dist x 0 < ε := by rw [Real.dist_eq, sub_zero, abs_of_pos hx0]; linarith [hx.2]
    obtain ⟨h1, h2, h3, h4, h5⟩ := hall hxε
    have hch := chic_eq hn ha.ne' h5 hx0.ne'
    have hy : yc n a x * chic n a x = ev (cS n a) x * Ec n a x := by
      rw [hch]; unfold yc; field_simp
    refine ⟨h4, by rw [hch]; exact mul_pos hx0 h1, by rw [hy]; exact h2, ?_, hch⟩
    have : gg (yc n a x) (chic n a x) = 2 * (ev (cS n a) x - x) * Ec n a x - (1 - x * Ec n a x) ^ 2 := by
      unfold gg
      rw [hch]; unfold yc; field_simp
    rw [this]; exact h3


/-! ### The centre curve solves the plane system -/

/-- N = n / (2 (1 − 2a²)) of the datum a (β = a, Q = 2a²). -/
def Nof (n a : ℝ) : ℝ := n / (2 * (1 - 2 * a ^ 2))

/-- κ = 2a²/(1 − 2a²) = Q/(1 − Q). -/
def kof (a : ℝ) : ℝ := 2 * a ^ 2 / (1 - 2 * a ^ 2)

/-- The derivative of y = c/x. -/
def dyc (n a x : ℝ) : ℝ := (ev (d⁄dX (cS n a)) x * x - ev (cS n a) x) / x ^ 2

theorem beta_center {n a : ℝ} (hn : 1 < n) {x : ℝ} (hx : |x| < rho0 n a) (hx0 : x ≠ 0) :
    DSS.EchoFreeAlgebra.beta x (ev (cS n a) x) (ev (pS n a) x) (ev (mS n a) x) = a := by
  have := center_beta (a := a) hn hx
  unfold DSS.EchoFreeAlgebra.beta
  rw [div_eq_iff (by positivity : 2 * x ≠ 0)]
  linarith

theorem center_curve_ode {n a : ℝ} (hn : 1 < n) (ha : 0 < a) (ha2 : 2 * a ^ 2 < 1) {x : ℝ}
    (hx : |x| < rho0 n a) (hx0 : 0 < x) (hxc : x < ev (cS n a) x) :
    HasDerivAt (yc n a) (dyc n a x) x ∧
      HasDerivAt (chic n a) (fld (kof a) (Nof n a) (yc n a x) (chic n a x) * dyc n a x) x := by
  obtain ⟨dB, dC, dP, dM⟩ := center_hasDerivAt (a := a) hn hx
  have hE := center_eqs (a := a) hn hx
  have hMc := center_M (a := a) hn hx hx0.ne'
  have hβ := beta_center (a := a) hn hx hx0.ne'
  have h1 : x - ev (cS n a) x ≠ 0 := by linarith
  have h2 : x + ev (cS n a) x ≠ 0 := by linarith
  have hQ : DSS.EchoFreeAlgebra.QQ x (ev (cS n a) x) (ev (pS n a) x) (ev (mS n a) x) = 2 * a ^ 2 := by
    unfold DSS.EchoFreeAlgebra.QQ; rw [hβ]
  have hQ1 : 1 - DSS.EchoFreeAlgebra.QQ x (ev (cS n a) x) (ev (pS n a) x) (ev (mS n a) x) ≠ 0 := by
    rw [hQ]; linarith
  obtain ⟨hW, hψ, hS3⟩ := DSS.EchoFreeAlgebra.S3_fields (b := ev (bS n a)) dC dP dM hE hx0.ne' h1 h2 hMc
    (by rw [hβ]; exact ha.ne') hQ1
  have hyc : HasDerivAt (yc n a) (dyc n a x) x := by
    have := hW.add_const 1
    refine (this.congr_of_eventuallyEq ?_).congr_deriv ?_
    · filter_upwards with y; unfold yc DSS.EchoFreeAlgebra.W; ring
    · unfold dyc DSS.EchoFreeAlgebra.dW; rfl
  refine ⟨hyc, ?_⟩
  have hψ' := hψ.const_sub 1
  have hnear : ∀ᶠ y in nhds x, |y| < rho0 n a ∧ y ≠ 0 := by
    have h1 : Metric.ball (0 : ℝ) (rho0 n a) ∈ nhds x := by
      have : x ∈ Metric.ball (0 : ℝ) (rho0 n a) := by simpa [Metric.mem_ball, Real.dist_eq] using hx
      exact Metric.isOpen_ball.mem_nhds this
    filter_upwards [h1, eventually_ne_nhds hx0.ne'] with y hy1 hy2
    exact ⟨by simpa [Metric.mem_ball, Real.dist_eq] using hy1, hy2⟩
  have hchic : HasDerivAt (chic n a)
      (-(DSS.EchoFreeAlgebra.dpsi x (ev (cS n a) x) (ev (pS n a) x) (ev (mS n a) x) (ev (d⁄dX (cS n a)) x)
        (ev (d⁄dX (pS n a)) x))) x := by
    refine (hψ'.congr_of_eventuallyEq ?_).congr_deriv (by ring)
    filter_upwards [hnear] with y hy
    unfold chic yc DSS.EchoFreeAlgebra.psi DSS.EchoFreeAlgebra.W
    rw [beta_center hn hy.1 hy.2]
  have hκ : kof a = DSS.EchoFreeAlgebra.kappa x (ev (cS n a) x) (ev (pS n a) x) (ev (mS n a) x) := by
    unfold DSS.EchoFreeAlgebra.kappa kof; rw [hQ]
  have hNN : Nof n a = DSS.EchoFreeAlgebra.NN n x (ev (cS n a) x) (ev (pS n a) x) (ev (mS n a) x) := by
    unfold DSS.EchoFreeAlgebra.NN Nof; rw [hQ]
  rw [← hκ, ← hNN] at hS3
  set W0 := DSS.EchoFreeAlgebra.W x (ev (cS n a) x) with hW0
  set ψ0 := DSS.EchoFreeAlgebra.psi x (ev (cS n a) x) (ev (pS n a) x) (ev (mS n a) x) with hψ0
  set dpsi0 := DSS.EchoFreeAlgebra.dpsi x (ev (cS n a) x) (ev (pS n a) x) (ev (mS n a) x) (ev (d⁄dX (cS n a)) x)
    (ev (d⁄dX (pS n a)) x) with hdp0
  have hy0 : yc n a x = W0 + 1 := by unfold yc; rw [hW0]; unfold DSS.EchoFreeAlgebra.W; ring
  have hc0 : chic n a x = 1 - ψ0 := by
    rw [hψ0]; unfold chic yc DSS.EchoFreeAlgebra.psi DSS.EchoFreeAlgebra.W; rw [hβ]
  have hW0pos : 0 < W0 := by
    rw [hW0]; unfold DSS.EchoFreeAlgebra.W
    have : 1 < ev (cS n a) x / x := by rw [lt_div_iff₀ hx0]; linarith
    linarith
  have hκ0 : 0 ≤ kof a := by
    unfold kof; apply div_nonneg (by positivity); linarith
  have hbr : 0 < br (kof a) (W0 + 1) (1 - ψ0) := br_pos hκ0 (by linarith) _
  have hbr' : br (kof a) (W0 + 1) (1 - ψ0) = W0 * (W0 + 2) + kof a * (W0 + ψ0) ^ 2 := by
    unfold br; ring
  refine hchic.congr_deriv ?_
  rw [hy0, hc0]
  unfold fld
  rw [hbr']
  rw [hbr'] at hbr
  have hdW : dyc n a x = DSS.EchoFreeAlgebra.dW x (ev (cS n a) x) (ev (d⁄dX (cS n a)) x) := rfl
  rw [hdW]
  rw [div_mul_eq_mul_div, eq_div_iff hbr.ne']
  linear_combination (-1 : ℝ) * hS3


/-! ### Composition: the solution from the centre reaches every y > 1 inside the cone -/

/-- The datum a of the centre solution for the parameter N: a² = (2N − n)/(4N), i.e. Q = 2a² = 1 − n/(2N). -/
def aof (n N : ℝ) : ℝ := Real.sqrt ((2 * N - n) / (4 * N))

theorem aof_spec {n N : ℝ} (hn : 1 < n) (hN : n / 2 < N) :
    0 < aof n N ∧ 2 * aof n N ^ 2 = 1 - n / (2 * N) ∧ Nof n (aof n N) = N ∧ kof (aof n N) = 2 * N / n - 1 := by
  have hN0 : 0 < N := by linarith
  have hpos : 0 < (2 * N - n) / (4 * N) := div_pos (by linarith) (by linarith)
  have hsq : aof n N ^ 2 = (2 * N - n) / (4 * N) := Real.sq_sqrt hpos.le
  have h2 : 2 * aof n N ^ 2 = 1 - n / (2 * N) := by rw [hsq]; field_simp; ring
  have h1 : 1 - 2 * aof n N ^ 2 = n / (2 * N) := by rw [h2]; ring
  refine ⟨Real.sqrt_pos.mpr hpos, h2, ?_, ?_⟩
  · unfold Nof; rw [h1]; field_simp
  · unfold kof; rw [h1, h2]; field_simp

theorem center_q_pos {n a : ℝ} (hn : 1 < n) (ha : 0 < a) {x : ℝ}
    (hx : |x| < rho0 n a) (hx0 : 0 < x) (hxc : x < ev (cS n a) x)
    (hg : 0 < gg (yc n a x) (chic n a x)) :
    0 < DSS.EchoFreeAlgebra.qq x (ev (cS n a) x) (ev (pS n a) x) (ev (mS n a) x) := by
  have hβ := beta_center (a := a) hn hx hx0.ne'
  have h := DSS.EchoFreeAlgebra.S4a (x := x) (c := ev (cS n a) x) (p := ev (pS n a) x) (m := ev (mS n a) x) hx0.ne'
    (by rw [hβ]; exact ha.ne')
  rw [hβ] at h
  have hW : 0 < DSS.EchoFreeAlgebra.W x (ev (cS n a) x) := by
    unfold DSS.EchoFreeAlgebra.W
    have : 1 < ev (cS n a) x / x := by rw [lt_div_iff₀ hx0]; linarith
    linarith
  have hpsi : DSS.EchoFreeAlgebra.psi x (ev (cS n a) x) (ev (pS n a) x) (ev (mS n a) x) = 1 - chic n a x := by
    unfold DSS.EchoFreeAlgebra.psi chic yc DSS.EchoFreeAlgebra.W; rw [hβ]; ring
  have hgg : 2 * DSS.EchoFreeAlgebra.W x (ev (cS n a) x) *
      (1 - DSS.EchoFreeAlgebra.psi x (ev (cS n a) x) (ev (pS n a) x) (ev (mS n a) x)) -
      DSS.EchoFreeAlgebra.psi x (ev (cS n a) x) (ev (pS n a) x) (ev (mS n a) x) ^ 2 =
      gg (yc n a x) (chic n a x) := by
    rw [hpsi]; unfold gg yc DSS.EchoFreeAlgebra.W; ring
  rw [hgg] at h
  have hpos : 0 < DSS.EchoFreeAlgebra.W x (ev (cS n a) x) * (DSS.EchoFreeAlgebra.W x (ev (cS n a) x) + 2) :=
    mul_pos hW (by linarith)
  have : 0 < 2 * a ^ 2 * gg (yc n a x) (chic n a x) := by positivity
  rw [← h] at this
  exact pos_of_mul_pos_left this hpos.le

theorem center_P_pos {n a : ℝ} (hn : 1 < n) (ha : a ≠ 0) {x : ℝ} (hx : |x| < rho0 n a) (hx0 : x ≠ 0) :
    0 < ev (pS n a) x ^ 2 + ev (mS n a) x ^ 2 := by
  by_contra h
  push Not at h
  have hp : ev (pS n a) x = 0 := by nlinarith [sq_nonneg (ev (pS n a) x), sq_nonneg (ev (mS n a) x)]
  have hm : ev (mS n a) x = 0 := by nlinarith [sq_nonneg (ev (pS n a) x), sq_nonneg (ev (mS n a) x)]
  have := center_beta (a := a) hn hx
  rw [hp, hm] at this
  have : a * x = 0 := by linarith
  rcases mul_eq_zero.mp this with h1 | h1
  · exact ha h1
  · exact hx0 h1

/-- **The solution from the centre reaches every y > 1 inside the cone** (row 56 without its hypotheses). -/
theorem center_reaches_cone {n N : ℝ} (hn : 1 < n) (hN : n / 2 < N) :
    ∃ a : ℝ, 0 < a ∧ 2 * a ^ 2 = 1 - n / (2 * N) ∧ ∃ x₁ : ℝ, 0 < x₁ ∧ x₁ < rho0 n a ∧
      (∀ x ∈ Ioc 0 x₁, 1 < yc n a x ∧ 0 < chic n a x ∧ yc n a x * chic n a x < 1 ∧
        0 < gg (yc n a x) (chic n a x) ∧
        0 < ev (pS n a) x ^ 2 + ev (mS n a) x ^ 2 ∧
        0 < DSS.EchoFreeAlgebra.qq x (ev (cS n a) x) (ev (pS n a) x) (ev (mS n a) x) ∧
        HasDerivAt (yc n a) (dyc n a x) x ∧
        HasDerivAt (chic n a) (fld (2 * N / n - 1) N (yc n a x) (chic n a x) * dyc n a x) x) ∧
      ∃ χ : ℝ → ℝ, χ (yc n a x₁) = chic n a x₁ ∧
        (∀ y ∈ Ioc 1 (yc n a x₁), HasDerivWithinAt χ (fld (2 * N / n - 1) N y (χ y)) (Ioc 1 (yc n a x₁)) y) ∧
        (∀ y ∈ Ioc 1 (yc n a x₁), 0 < χ y ∧ y * χ y < 1 ∧ 0 < gg y (χ y)) ∧
        Tendsto (fun y => 1 - χ y) (𝓝[>] 1) (𝓝 0) := by
  have hN0 : 0 < N := by linarith
  obtain ⟨ha, h2a, hNa, hka⟩ := aof_spec hn hN
  set a := aof n N with hadef
  have hnN : 0 < n / (2 * N) := by positivity
  have ha2 : 2 * a ^ 2 < 1 := by rw [h2a]; linarith
  obtain ⟨x₁, hx₁, hx₁ρ, hst⟩ := center_start hn ha
  have hκ0 : 0 ≤ 2 * N / n - 1 := by
    rw [sub_nonneg, le_div_iff₀ (by linarith)]; linarith
  have hκN : 1 + (2 * N / n - 1) < 2 * N := by
    have : 2 * N / n < 2 * N := by
      rw [div_lt_iff₀ (by linarith)]; nlinarith
    linarith
  have hstart := hst x₁ ⟨hx₁, le_rfl⟩
  obtain ⟨hxc1, hχ1, hyχ1, hg1, hch1⟩ := hstart
  have hy1 : 1 < yc n a x₁ := by
    unfold yc; rw [lt_div_iff₀ hx₁]; linarith
  have hlow : ∀ x ∈ Ioc 0 x₁, |x| < rho0 n a := fun x hx => by
    rw [abs_of_pos hx.1]; exact lt_of_le_of_lt hx.2 hx₁ρ
  refine ⟨a, ha, h2a, x₁, hx₁, hx₁ρ, ?_, ?_⟩
  · intro x hx
    obtain ⟨hxc, hχ, hyχ, hg, -⟩ := hst x hx
    have hy : 1 < yc n a x := by unfold yc; rw [lt_div_iff₀ hx.1]; linarith
    obtain ⟨hy', hχ'⟩ := center_curve_ode hn ha ha2 (hlow x hx) hx.1 hxc
    rw [hka, hNa] at hχ'
    exact ⟨hy, hχ, hyχ, hg, center_P_pos hn ha.ne' (hlow x hx) hx.1.ne', center_q_pos hn ha (hlow x hx) hx.1 hxc hg,
      hy', hχ'⟩
  · obtain ⟨χ, hχb, hode, hcone⟩ := cone_exists_Ioc (κ := 2 * N / n - 1) (N := N) hκ0 hN0 hy1 hχ1 hyχ1
    have hg0 : 0 < gg (yc n a x₁) (χ (yc n a x₁)) := by rw [hχb]; exact hg1
    have hS4 := S4_invariant_Ioc hκ0 hκN hode hcone hg0
    refine ⟨χ, hχb, hode, fun y hy => ⟨(hcone y hy).1, (hcone y hy).2, hS4 y hy⟩, ?_⟩
    exact psi_tendsto hy1 hcone (fun y hy => by have := hS4 y hy; unfold gg at this; linarith)


/-! ### Uniqueness among the sums of power series -/

theorem coeff_zero_of_ev_zero {ρ : ℝ} (hρ : 0 < ρ) {g : ℝ⟦X⟧} (hg : Ok ρ g)
    (h0 : ∀ x : ℝ, 0 < x → x < ρ → ev g x = 0) : coeff 0 g = 0 := by
  have hc := ev_continuousAt hg hρ
  have h1 : Tendsto (ev g) (𝓝[>] 0) (𝓝 (ev g 0)) := hc.tendsto.mono_left nhdsWithin_le_nhds
  have h2 : Tendsto (ev g) (𝓝[>] 0) (𝓝 0) := by
    refine tendsto_const_nhds.congr' ?_
    filter_upwards [Ioo_mem_nhdsGT hρ] with x hx
    exact (h0 x hx.1 hx.2).symm
  have := tendsto_nhds_unique h1 h2
  rwa [ev_zero] at this

/-- A series that is `Ok ρ` and whose sum vanishes on (0, ρ) is zero. -/
theorem eq_zero_of_ev_zero {ρ : ℝ} (hρ : 0 < ρ) : ∀ (k : ℕ) (g : ℝ⟦X⟧), Ok ρ g →
    (∀ x : ℝ, 0 < x → x < ρ → ev g x = 0) → coeff k g = 0 := by
  intro k
  induction k with
  | zero => exact fun g hg h0 => coeff_zero_of_ev_zero hρ hg h0
  | succ k ih =>
    intro g hg h0
    have hz := coeff_zero_of_ev_zero hρ hg h0
    rw [← coeff_sh]
    refine ih (sh g) (ok_sh_of hg) fun x hx hxρ => ?_
    have habs : |x| < ρ := by rw [abs_of_pos hx]; exact hxρ
    have := ev_sh hg habs
    rw [h0 x hx hxρ, hz] at this
    have : x * ev (sh g) x = 0 := by linarith
    rcases mul_eq_zero.mp this with h | h
    · exact absurd h hx.ne'
    · exact h

theorem series_eq_of_ev_eq {ρ : ℝ} (hρ : 0 < ρ) {f g : ℝ⟦X⟧} (hf : Ok ρ f) (hg : Ok ρ g)
    (h : ∀ x : ℝ, 0 < x → x < ρ → ev f x = ev g x) : f = g := by
  have : f - g = 0 := by
    ext k
    rw [map_zero]
    refine eq_zero_of_ev_zero hρ k (f - g) (hf.sub hg) fun x hx hxρ => ?_
    rw [ev_sub hf hg (by rw [abs_of_pos hx]; exact hxρ), h x hx hxρ, sub_self]
  exact sub_eq_zero.mp this

/-- The functions' equations E1–E4 for sums of series with positive radius give the formal ones. -/
theorem sol_of_eqs {n ρ : ℝ} (hρ : 0 < ρ) {b c p m : ℝ⟦X⟧} (hb : Ok ρ b) (hc : Ok ρ c) (hp : Ok ρ p)
    (hm : Ok ρ m)
    (hE : ∀ x : ℝ, 0 < x → x < ρ → CssConstraint.Eqs n x (ev b x) (ev c x) (ev p x) (ev m x) (ev (d⁄dX b) x)
      (ev (d⁄dX c) x) (ev (d⁄dX p) x) (ev (d⁄dX m) x)) : Sol n b c p m := by
  have o1 := Ok.one ρ
  have oX := Ok.X ρ
  have hb1 : Ok ρ (b - 1) := hb.sub o1
  have hP : Ok ρ (p ^ 2 + m ^ 2) := hp.pow2.add hm.pow2
  have hpm : Ok ρ (p + m) := hp.add hm
  have hG : Ok ρ (Gs n b c) := (hc.mul hb1).C_mul (n - 1)
  have hGp : Ok ρ (Gs n b c * p) := hG.mul hp
  have hcp : Ok ρ (c * p) := hc.mul hp
  have hcm : Ok ρ (c * m) := hc.mul hm
  have hcpm : Ok ρ (C (n / 2) * (c * (p + m))) := (hc.mul hpm).C_mul (n / 2)
  have hGm : Ok ρ (Gs n b c * m) := hG.mul hm
  have hab : ∀ x : ℝ, 0 < x → x < ρ → |x| < ρ := fun x hx hxρ => by rw [abs_of_pos hx]; exact hxρ
  refine ⟨?_, ?_, ?_, ?_⟩
  · refine series_eq_of_ev_eq hρ (oX.mul hc.deriv) hG fun x hx hxρ => ?_
    have hx' := hab x hx hxρ
    have eG : ev (Gs n b c) x = (n - 1) * (ev c x * (ev b x - 1)) := by
      unfold Gs; rw [ev_C_mul, ev_mul hc hb1 hx', ev_sub hb o1 hx', ev_one]
    rw [ev_mul oX hc.deriv hx', ev_X, eG]
    linarith [(hE x hx hxρ).e1]
  · refine series_eq_of_ev_eq hρ (oX.mul hb.deriv) ((hb.mul hP).sub ((hb.mul hb1).C_mul (n - 1))) fun x hx hxρ => ?_
    have hx' := hab x hx hxρ
    rw [ev_mul oX hb.deriv hx', ev_X, ev_sub (hb.mul hP) ((hb.mul hb1).C_mul (n - 1)) hx', ev_mul hb hP hx',
      ev_add hp.pow2 hm.pow2 hx', ev_pow2 hp hx', ev_pow2 hm hx', ev_C_mul, ev_mul hb hb1 hx',
      ev_sub hb o1 hx', ev_one]
    linarith [(hE x hx hxρ).e2]
  · refine series_eq_of_ev_eq hρ ((oX.mul (oX.sub hc)).mul hp.deriv) ((hGp.sub hcp).add hcpm) fun x hx hxρ => ?_
    have hx' := hab x hx hxρ
    have eG : ev (Gs n b c) x = (n - 1) * (ev c x * (ev b x - 1)) := by
      unfold Gs; rw [ev_C_mul, ev_mul hc hb1 hx', ev_sub hb o1 hx', ev_one]
    have eXc : ev (X - c) x = x - ev c x := by rw [ev_sub oX hc hx', ev_X]
    rw [ev_mul (oX.mul (oX.sub hc)) hp.deriv hx', ev_mul oX (oX.sub hc) hx', ev_X, eXc,
      ev_add (hGp.sub hcp) hcpm hx', ev_sub hGp hcp hx', ev_mul hG hp hx', ev_mul hc hp hx', ev_C_mul,
      ev_mul hc hpm hx', ev_add hp hm hx', eG]
    linarith [(hE x hx hxρ).e3]
  · refine series_eq_of_ev_eq hρ ((oX.mul (oX.add hc)).mul hm.deriv)
      (((hGm.neg).add hcm).sub hcpm) fun x hx hxρ => ?_
    have hx' := hab x hx hxρ
    have eG : ev (Gs n b c) x = (n - 1) * (ev c x * (ev b x - 1)) := by
      unfold Gs; rw [ev_C_mul, ev_mul hc hb1 hx', ev_sub hb o1 hx', ev_one]
    have eXc' : ev (X + c) x = x + ev c x := by rw [ev_add oX hc hx', ev_X]
    rw [ev_mul (oX.mul (oX.add hc)) hm.deriv hx', ev_mul oX (oX.add hc) hx', ev_X, eXc',
      ev_sub ((hGm.neg).add hcm) hcpm hx', ev_add hGm.neg hcm hx', ev_neg, ev_mul hG hm hx', ev_mul hc hm hx',
      ev_C_mul, ev_mul hc hpm hx', ev_add hp hm hx', eG]
    linarith [(hE x hx hxρ).e4]

/-- **Uniqueness.** Sums of series with positive radius that solve E1–E4 for 0 < x < ρ, with b₀ = c₀ = 1 and p₁ = a,
are the centre series `bS`, `cS`, `pS`, `mS` (n > 1). -/
theorem center_unique {n a ρ : ℝ} (hn : 1 < n) (hρ : 0 < ρ) {b c p m : ℝ⟦X⟧} (hb : Ok ρ b) (hc : Ok ρ c)
    (hp : Ok ρ p) (hm : Ok ρ m)
    (hE : ∀ x : ℝ, 0 < x → x < ρ → CssConstraint.Eqs n x (ev b x) (ev c x) (ev p x) (ev m x) (ev (d⁄dX b) x)
      (ev (d⁄dX c) x) (ev (d⁄dX p) x) (ev (d⁄dX m) x))
    (hb0 : coeff 0 b = 1) (hc0 : coeff 0 c = 1) (hp1 : coeff 1 p = a) :
    b = bS n a ∧ c = cS n a ∧ p = pS n a ∧ m = mS n a :=
  centre_unique (by linarith) (by linarith) (center_sol_ne hn) (sol_of_eqs hρ hb hc hp hm hE) hb0 hc0 hp1


end

end DSS.EchoFreeStart
