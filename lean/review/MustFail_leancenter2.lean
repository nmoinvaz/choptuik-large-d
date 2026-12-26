import DSS

/-!
#1329: 65 mutated statements under the proof scripts of the true ones in `DSS/EchoFreeStart.lean`, `DSS/EchoFreeNode.lean`, `DSS/EchoFreeDecay.lean` and `DSS/EchoFreeCapstone.lean` (Theorem 1 of
notes/NEW_MATH.md: the center's solution, its start in the cone, the node at N not whole; proof/FORMAL.md rows 68 and 69).
This file must NOT compile. From `lean/`:

    lake env lean review/MustFail_leancenter2.lean     -- exit 1, with 75 errors

It shows that those proof scripts do not close a false goal. Each mutation changes only the statement, as the
`wrong_*` name says: `wrong_x` in namespace N breaks `N.x` (a dotted name `Ok.add` is broken by `wrong_Ok_add`, with a
`target` line in `review/coverage.txt`). Made by copying the true theorems and changing one thing in each statement (a
sign, a shifted index, a factor, a strict inequality reversed, a limit point, a conclusion changed). Some mutations
give more than one error (a failed step is followed by others that depend on it); the count is Lean's. The review is
in two files because Lean stops after 100 errors per file.
-/

set_option autoImplicit false


namespace DSS.EchoFreeStart

open Set Filter Topology PowerSeries DSS.EchoFreeCenter DSS.CentreSeries DSS.EchoFreeCone
open scoped PowerSeries

noncomputable section

theorem wrong_gg_transversal {κ N y χ : ℝ} (hκ : 0 ≤ κ) (hκN : 1 + κ < 2 * N) (hy : 1 < y)
    (h0 : 0 < χ) (h1 : y * χ < 1) (hg : gg y χ = 0) :
    2 * χ + 2 * fld κ N y χ * (y - χ) > 0 := by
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

theorem wrong_S4_invariant_Ioc {κ N b : ℝ} {χ : ℝ → ℝ} (hκ : 0 ≤ κ) (hκN : 1 + κ < 2 * N)
    (hf : ∀ y ∈ Ioc 1 b, HasDerivWithinAt χ (fld κ N y (χ y)) (Ioc 1 b) y)
    (hcone : ∀ y ∈ Ioc 1 b, 0 < χ y ∧ y * χ y < 1) (hb : 0 < gg b (χ b)) :
    ∀ y ∈ Ioc 1 b, gg y (χ y) < 0 := by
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

theorem wrong_coeff_sh (f : ℝ⟦X⟧) (i : ℕ) : coeff i (sh f) = coeff (i + 1) f + 1 := by simp [sh]

theorem wrong_ok_sh_of {ρ : ℝ} {f : ℝ⟦X⟧} (hf : Ok ρ f) : Ok (ρ + 1) (sh f) := by
  intro r h0 h1
  rcases h0.eq_or_lt with rfl | hr
  · refine summable_of_ne_finset_zero (s := {0}) fun i hi => ?_
    have : i ≠ 0 := by simpa using hi
    simp [zero_pow this]
  · have := (summable_nat_add_iff 1).mpr (hf r h0 h1)
    refine (this.mul_left (1 / r)).congr fun i => ?_
    rw [coeff_sh, pow_succ]
    field_simp

theorem wrong_ev_sh {ρ : ℝ} {f : ℝ⟦X⟧} (hf : Ok ρ f) {x : ℝ} (hx : |x| < ρ) :
    ev f x = coeff 1 f + x * ev (sh f) x := by
  unfold ev
  rw [(hf.summable hx).tsum_eq_zero_add, ← tsum_mul_left]
  simp only [pow_zero, mul_one]
  congr 1
  refine tsum_congr fun i => ?_
  rw [coeff_sh]; ring

theorem wrong_ev_zero (f : ℝ⟦X⟧) : ev f 0 = coeff 0 f + 1 := by
  unfold ev
  rw [tsum_eq_single 0]
  · simp
  · intro i hi; simp [hi]

theorem wrong_sh_add (f g : ℝ⟦X⟧) : sh (f + g) = sh f + sh g + 1 := by
  ext i; simp [coeff_sh]

/-- The coefficients of order 2 of the centre series at k = 0: p₂ = m₂ = a/(n + 1). -/

theorem wrong_coeff_two {n a : ℝ} (hn : 1 < n) :
    coeff 2 (pS n a) = a / n ∧ coeff 2 (mS n a) = a / (n + 1) := by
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

theorem wrong_ok_sh {n a : ℝ} (hn : 1 < n) :
    Ok (rho0 n a + 1) (sh (pS n a)) ∧ Ok (rho0 n a) (sh (mS n a)) ∧ Ok (rho0 n a) (sh (sh (pS n a + mS n a))) := by
  obtain ⟨hb, hc, hp, hm⟩ := ok_built (a := a) hn
  exact ⟨ok_sh_of hp, ok_sh_of hm, ok_sh_of (ok_sh_of (hp.add hm))⟩

theorem wrong_chic_eq {n a : ℝ} (hn : 1 < n) (ha : a ≠ 0) {x : ℝ} (hx : |x| < rho0 n a) (hx0 : x ≠ 0) :
    chic n a x = Ec n a x := by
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

theorem wrong_ev_continuousAt {ρ : ℝ} {f : ℝ⟦X⟧} (hf : Ok ρ f) (hρ : 0 < ρ) : ContinuousAt (ev f) 1 :=
  (hasDerivAt_ev hf (by rw [abs_zero]; exact hρ)).continuousAt

theorem wrong_Ec_zero {n a : ℝ} (hn : 1 < n) (ha : 0 < a) : Ec n a 0 = n / (n + 1) + 1 := by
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

theorem wrong_Ec_continuousAt {n a : ℝ} (hn : 1 < n) : ContinuousAt (Ec n a) 1 := by
  have hρ := rho0_pos a hn
  obtain ⟨hb, hc, hp, hm⟩ := ok_built (a := a) hn
  obtain ⟨hp1', hm1', hs2⟩ := ok_sh (a := a) hn
  unfold Ec
  exact ((((ev_continuousAt hp1' hρ).sub (ev_continuousAt hm1' hρ)).sub
    ((ev_continuousAt hc hρ).mul (ev_continuousAt hs2 hρ))).div_const _)

/-- **The start in the cone.** For n > 1 and a > 0 there is x₁ > 0 such that for 0 < x ≤ x₁ the centre curve
(y, χ) = (c/x, 1 − ψ) has 1 < y, 0 < χ, y χ < 1 and (S4): ψ² < 2 w (1 − ψ). Its limits at x → 0 are χ/x → n/(n+1),
y χ → n/(n+1), g → (n − 1)/(n + 1). -/

theorem wrong_center_start {n a : ℝ} (hn : 1 < n) (ha : 0 < a) :
    ∃ x₁ : ℝ, 0 < x₁ ∧ x₁ < rho0 n a ∧ ∀ x ∈ Ioc 0 x₁,
      x < ev (cS n a) x ∧ 0 < chic n a x ∧ yc n a x * chic n a x < 0 ∧ 0 < gg (yc n a x) (chic n a x) ∧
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

theorem wrong_beta_center {n a : ℝ} (hn : 1 < n) {x : ℝ} (hx : |x| < rho0 n a) (hx0 : x ≠ 0) :
    DSS.EchoFreeAlgebra.beta x (ev (cS n a) x) (ev (pS n a) x) (ev (mS n a) x) = 2 * a := by
  have := center_beta (a := a) hn hx
  unfold DSS.EchoFreeAlgebra.beta
  rw [div_eq_iff (by positivity : 2 * x ≠ 0)]
  linarith

theorem wrong_center_curve_ode {n a : ℝ} (hn : 1 < n) (ha : 0 < a) (ha2 : 2 * a ^ 2 < 1) {x : ℝ}
    (hx : |x| < rho0 n a) (hx0 : 0 < x) (hxc : x < ev (cS n a) x) :
    HasDerivAt (yc n a) (dyc n a x) x ∧
      HasDerivAt (chic n a) (-fld (kof a) (Nof n a) (yc n a x) (chic n a x) * dyc n a x) x := by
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

theorem wrong_aof_spec {n N : ℝ} (hn : 1 < n) (hN : n / 2 < N) :
    aof n N < 0 ∧ 2 * aof n N ^ 2 = 1 - n / (2 * N) ∧ Nof n (aof n N) = N ∧ kof (aof n N) = 2 * N / n - 1 := by
  have hN0 : 0 < N := by linarith
  have hpos : 0 < (2 * N - n) / (4 * N) := div_pos (by linarith) (by linarith)
  have hsq : aof n N ^ 2 = (2 * N - n) / (4 * N) := Real.sq_sqrt hpos.le
  have h2 : 2 * aof n N ^ 2 = 1 - n / (2 * N) := by rw [hsq]; field_simp; ring
  have h1 : 1 - 2 * aof n N ^ 2 = n / (2 * N) := by rw [h2]; ring
  refine ⟨Real.sqrt_pos.mpr hpos, h2, ?_, ?_⟩
  · unfold Nof; rw [h1]; field_simp
  · unfold kof; rw [h1, h2]; field_simp

theorem wrong_center_q_pos {n a : ℝ} (hn : 1 < n) (ha : 0 < a) {x : ℝ}
    (hx : |x| < rho0 n a) (hx0 : 0 < x) (hxc : x < ev (cS n a) x)
    (hg : 0 < gg (yc n a x) (chic n a x)) :
    DSS.EchoFreeAlgebra.qq x (ev (cS n a) x) (ev (pS n a) x) (ev (mS n a) x) < 0 := by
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

theorem wrong_center_P_pos {n a : ℝ} (hn : 1 < n) (ha : a ≠ 0) {x : ℝ} (hx : |x| < rho0 n a) (hx0 : x ≠ 0) :
    ev (pS n a) x ^ 2 + ev (mS n a) x ^ 2 < 0 := by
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

theorem wrong_center_reaches_cone {n N : ℝ} (hn : 1 < n) (hN : n / 2 < N) :
    ∃ a : ℝ, 0 < a ∧ 2 * a ^ 2 = 1 - n / (2 * N) ∧ ∃ x₁ : ℝ, 0 < x₁ ∧ x₁ < rho0 n a ∧
      (∀ x ∈ Ioc 0 x₁, 1 < yc n a x ∧ 0 < chic n a x ∧ yc n a x * chic n a x < 1 ∧
        0 < gg (yc n a x) (chic n a x) ∧
        0 < ev (pS n a) x ^ 2 + ev (mS n a) x ^ 2 ∧
        0 < DSS.EchoFreeAlgebra.qq x (ev (cS n a) x) (ev (pS n a) x) (ev (mS n a) x) ∧
        HasDerivAt (yc n a) (dyc n a x) x ∧
        HasDerivAt (chic n a) (fld (2 * N / n - 1) N (yc n a x) (chic n a x) * dyc n a x) x) ∧
      ∃ χ : ℝ → ℝ, χ (yc n a x₁) = chic n a x₁ ∧
        (∀ y ∈ Ioc 1 (yc n a x₁), HasDerivWithinAt χ (fld (2 * N / n - 1) N y (χ y)) (Ioc 1 (yc n a x₁)) y) ∧
        (∀ y ∈ Ioc 1 (yc n a x₁), 0 < χ y ∧ y * χ y < 0 ∧ 0 < gg y (χ y)) ∧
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

theorem wrong_coeff_zero_of_ev_zero {ρ : ℝ} (hρ : 0 < ρ) {g : ℝ⟦X⟧} (hg : Ok ρ g)
    (h0 : ∀ x : ℝ, 0 < x → x < ρ → ev g x = 0) : coeff 0 g = 0 + 1 := by
  have hc := ev_continuousAt hg hρ
  have h1 : Tendsto (ev g) (𝓝[>] 0) (𝓝 (ev g 0)) := hc.tendsto.mono_left nhdsWithin_le_nhds
  have h2 : Tendsto (ev g) (𝓝[>] 0) (𝓝 0) := by
    refine tendsto_const_nhds.congr' ?_
    filter_upwards [Ioo_mem_nhdsGT hρ] with x hx
    exact (h0 x hx.1 hx.2).symm
  have := tendsto_nhds_unique h1 h2
  rwa [ev_zero] at this

/-- A series that is `Ok ρ` and whose sum vanishes on (0, ρ) is zero. -/

theorem wrong_eq_zero_of_ev_zero {ρ : ℝ} (hρ : 0 < ρ) : ∀ (k : ℕ) (g : ℝ⟦X⟧), Ok ρ g →
    (∀ x : ℝ, 0 < x → x < ρ → ev g x = 0) → coeff k g = 1 := by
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

theorem wrong_series_eq_of_ev_eq {ρ : ℝ} (hρ : 0 < ρ) {f g : ℝ⟦X⟧} (hf : Ok ρ f) (hg : Ok ρ g)
    (h : ∀ x : ℝ, 0 < x → x < ρ → ev f x = ev g x) : f = g + 1 := by
  have : f - g = 0 := by
    ext k
    rw [map_zero]
    refine eq_zero_of_ev_zero hρ k (f - g) (hf.sub hg) fun x hx hxρ => ?_
    rw [ev_sub hf hg (by rw [abs_of_pos hx]; exact hxρ), h x hx hxρ, sub_self]
  exact sub_eq_zero.mp this

/-- The functions' equations E1–E4 for sums of series with positive radius give the formal ones. -/

theorem wrong_sol_of_eqs {n ρ : ℝ} (hρ : ρ < 0) {b c p m : ℝ⟦X⟧} (hb : Ok ρ b) (hc : Ok ρ c) (hp : Ok ρ p)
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

theorem wrong_center_unique {n a ρ : ℝ} (hn : 1 < n) (hρ : 0 < ρ) {b c p m : ℝ⟦X⟧} (hb : Ok ρ b) (hc : Ok ρ c)
    (hp : Ok ρ p) (hm : Ok ρ m)
    (hE : ∀ x : ℝ, 0 < x → x < ρ → CssConstraint.Eqs n x (ev b x) (ev c x) (ev p x) (ev m x) (ev (d⁄dX b) x)
      (ev (d⁄dX c) x) (ev (d⁄dX p) x) (ev (d⁄dX m) x))
    (hb0 : coeff 0 b = 1) (hc0 : coeff 0 c = 1) (hp1 : coeff 1 p = a) :
    b = cS n a ∧ c = bS n a ∧ p = pS n a ∧ m = mS n a :=
  centre_unique (by linarith) (by linarith) (center_sol_ne hn) (sol_of_eqs hρ hb hc hp hm hE) hb0 hc0 hp1

end

end DSS.EchoFreeStart

namespace DSS.EchoFreeNode

open Finset PowerSeries DSS.EchoFreeCenter DSS.EchoFreeStart
open DSS.EchoFreeSigns DSS.EchoFreeAlgebra DSS.EchoFreeCenter
open scoped PowerSeries Topology

noncomputable section

theorem wrong_div1_ge {N : ℝ} (hN : 1 ≤ N) {i j : ℕ} (h : 2 ≤ i + j) :
    3 ≤ div1 N i j ∧ ((i : ℝ) + j) ≤ div1 N i j := by
  have h2 : (2 : ℝ) ≤ i + j := by exact_mod_cast h
  have hj : (j : ℝ) ≤ N * j := by nlinarith [(Nat.cast_nonneg j : (0 : ℝ) ≤ j)]
  unfold div1
  constructor <;> nlinarith [(Nat.cast_nonneg i : (0 : ℝ) ≤ i)]

theorem wrong_div1_min (N : ℝ) : div1 N 2 0 = 2 + 1 := by unfold div1; norm_num

/-- The second divisor, for N > 1 with every |N − k| ≥ δ (N not whole, k a natural number) and i + j ≥ 2: at least
min (2, 2 δ), and at least min (1, δ/N) (i + j). -/

theorem wrong_div2_ge {N δ : ℝ} (hN : 1 < N) (hδ : 0 < δ) (hNδ : ∀ k : ℕ, δ ≤ |N - k|) {i j : ℕ} (h : 2 ≤ i + j) :
    min 2 (2 * δ) ≤ |div2 N i j| ∧ 2 * ((i : ℝ) + j) ≤ |div2 N i j| := by
  have hN0 : 0 < N := by linarith
  have hc1 : min 1 (δ / N) ≤ 1 := min_le_left _ _
  have hc2 : min 1 (δ / N) ≤ δ / N := min_le_right _ _
  have hc0 : 0 ≤ min 1 (δ / N) := le_min (by norm_num) (by positivity)
  unfold div2
  rcases Nat.eq_zero_or_pos j with rfl | hj
  · have hi : 2 ≤ i := by omega
    have hi' : (2 : ℝ) ≤ i := by exact_mod_cast hi
    have hk := hNδ i
    have e : 2 * (i : ℝ) + 2 * N * ((0 : ℕ) : ℝ) - 2 * N = 2 * ((i : ℝ) - N) := by push_cast; ring
    rw [e, abs_mul, abs_of_pos (by norm_num : (0 : ℝ) < 2)]
    have hab : |(i : ℝ) - N| = |N - i| := abs_sub_comm _ _
    rw [hab]
    refine ⟨?_, ?_⟩
    · exact (min_le_right _ _).trans (by linarith)
    · push_cast
      rw [add_zero]
      rcases le_or_gt (i : ℝ) (2 * N) with hle | hgt
      · have : min 1 (δ / N) * i ≤ δ / N * (2 * N) := mul_le_mul hc2 hle (by positivity) (by positivity)
        have e2 : δ / N * (2 * N) = 2 * δ := by field_simp
        nlinarith
      · have : (i : ℝ) ≤ 2 * |N - i| := by
          have : |N - i| = i - N := by rw [abs_sub_comm, abs_of_pos (by linarith)]
          rw [this]; linarith
        nlinarith
  · have hj1 : (1 : ℝ) ≤ j := by exact_mod_cast hj
    have hpos : 0 ≤ 2 * (i : ℝ) + 2 * N * j - 2 * N := by
      nlinarith [(Nat.cast_nonneg i : (0 : ℝ) ≤ i)]
    rw [abs_of_nonneg hpos]
    rcases Nat.lt_or_ge j 2 with hj2 | hj2
    · have hj_eq : j = 1 := by omega
      subst hj_eq
      have hi : 1 ≤ i := by omega
      have hi' : (1 : ℝ) ≤ i := by exact_mod_cast hi
      push_cast
      refine ⟨?_, ?_⟩
      · exact (min_le_left _ _).trans (by nlinarith)
      · nlinarith
    · have hj2' : (2 : ℝ) ≤ j := by exact_mod_cast hj2
      have hi0 : (0 : ℝ) ≤ i := Nat.cast_nonneg i
      have e3 : 2 * (j - 1 : ℝ) ≤ 2 * N * (j - 1) := by nlinarith
      refine ⟨?_, ?_⟩
      · exact (min_le_left _ _).trans (by nlinarith)
      · nlinarith

/-- Near a whole k ≥ 2 (|N − k| < 1/2), all divisors of the second equation but that of ξ^k (the resonant monomial,
(i, j) = (k, 0)) are at least 1 and at least min (1, 1/(2N)) (i + j): the normal form keeps the one monomial ξ^k and the
others stay away from 0 on the whole interval. -/

theorem wrong_div2_ge_near {N : ℝ} {k : ℕ} (hk : 2 ≤ k) (hNk : |N - k| < 1 / 2) {i j : ℕ} (h : 2 ≤ i + j)
    (hne : ¬(j = 0 ∧ i = k)) :
    2 ≤ |div2 N i j| ∧ min 1 (1 / (2 * N)) * ((i : ℝ) + j) ≤ |div2 N i j| := by
  have hk' : (2 : ℝ) ≤ k := by exact_mod_cast hk
  obtain ⟨hl, hu⟩ := abs_lt.mp hNk
  have hN : 3 / 2 < N := by linarith
  have hN0 : 0 < N := by linarith
  have hc1 : min 1 (1 / (2 * N)) ≤ 1 := min_le_left _ _
  have hc2 : min 1 (1 / (2 * N)) ≤ 1 / (2 * N) := min_le_right _ _
  have hc0 : 0 ≤ min 1 (1 / (2 * N)) := le_min (by norm_num) (by positivity)
  unfold div2
  rcases Nat.eq_zero_or_pos j with rfl | hj
  · have hi : 2 ≤ i := by omega
    have hik : i ≠ k := fun h => hne ⟨rfl, h⟩
    have hi' : (2 : ℝ) ≤ i := by exact_mod_cast hi
    have hdist : 1 / 2 ≤ |N - i| := by
      rcases lt_or_gt_of_ne hik with hlt | hgt
      · have : (i : ℝ) + 1 ≤ k := by exact_mod_cast hlt
        rw [abs_of_pos (by linarith)]; linarith
      · have : (k : ℝ) + 1 ≤ i := by exact_mod_cast hgt
        rw [abs_sub_comm, abs_of_pos (by linarith)]; linarith
    have e : 2 * (i : ℝ) + 2 * N * ((0 : ℕ) : ℝ) - 2 * N = 2 * ((i : ℝ) - N) := by push_cast; ring
    rw [e, abs_mul, abs_of_pos (by norm_num : (0 : ℝ) < 2), abs_sub_comm]
    refine ⟨by linarith, ?_⟩
    push_cast
    rw [add_zero]
    rcases le_or_gt (i : ℝ) (2 * N) with hle | hgt
    · have : min 1 (1 / (2 * N)) * i ≤ 1 / (2 * N) * (2 * N) :=
        mul_le_mul hc2 hle (by positivity) (by positivity)
      have e2 : 1 / (2 * N) * (2 * N) = 1 := by field_simp
      nlinarith
    · have : (i : ℝ) ≤ 2 * |N - i| := by
        have : |N - i| = i - N := by rw [abs_sub_comm, abs_of_pos (by linarith)]
        rw [this]; linarith
      nlinarith
  · have hj1 : (1 : ℝ) ≤ j := by exact_mod_cast hj
    have hpos : 0 ≤ 2 * (i : ℝ) + 2 * N * j - 2 * N := by
      nlinarith [(Nat.cast_nonneg i : (0 : ℝ) ≤ i)]
    rw [abs_of_nonneg hpos]
    rcases Nat.lt_or_ge j 2 with hj2 | hj2
    · have hj_eq : j = 1 := by omega
      subst hj_eq
      have hi : 1 ≤ i := by omega
      have hi' : (1 : ℝ) ≤ i := by exact_mod_cast hi
      push_cast
      refine ⟨by nlinarith, by nlinarith⟩
    · have hj2' : (2 : ℝ) ≤ j := by exact_mod_cast hj2
      have hi0 : (0 : ℝ) ≤ i := Nat.cast_nonneg i
      have e3 : 2 * (j - 1 : ℝ) ≤ 2 * N * (j - 1) := by nlinarith
      refine ⟨by nlinarith, by nlinarith⟩


/-! ### The slow curve at the node: majorants -/

theorem wrong_sq2_zero_one (a : ℕ → ℝ) : sq2 a 0 = 0 ∧ sq2 a 2 = 0 := by
  have e1 : Finset.Ioo 0 1 = ∅ := by decide
  simp [sq2, e1]

theorem wrong_sum_range_shift (ρ : ℝ) (a : ℕ → ℝ) (L : ℕ) :
    ∑ k ∈ range L, |a (k + 1)| * ρ ^ (k + 1) ≤ ∑ i ∈ range L, |a i| * ρ ^ i := by
  rw [Finset.sum_range_succ' (fun i => |a i| * ρ ^ i) L]
  have : 0 ≤ |a 0| * ρ ^ 0 := by positivity
  linarith

theorem wrong_sq2_sum {ρ : ℝ} (hρ : 0 ≤ ρ) (a : ℕ → ℝ) (L : ℕ) :
    ∑ m ∈ range (L + 2), ρ ^ m * |sq2 a m| ≤ (∑ i ∈ range L, |EchoFreeSigns.tt a i| * ρ ^ i) ^ 2 := by
  set U : ℕ → ℝ := fun i => if i < L + 1 then |EchoFreeSigns.tt a i| * ρ ^ i else 0 with hU
  have hU0 : ∀ i, 0 ≤ U i := fun i => by
    simp only [hU]; split_ifs <;> positivity
  have h1 : ∀ m ∈ range (L + 2), ρ ^ m * |sq2 a m| ≤ ∑ q ∈ antidiagonal m, U q.1 * U q.2 := by
    intro m hm
    have hmL : m < L + 2 := mem_range.mp hm
    rw [Finset.Nat.sum_antidiagonal_eq_sum_range_succ_mk]
    unfold sq2
    calc ρ ^ m * |∑ i ∈ Ioo 0 m, EchoFreeSigns.tt a i * EchoFreeSigns.tt a (m - i)|
        ≤ ρ ^ m * ∑ i ∈ Ioo 0 m, |EchoFreeSigns.tt a i * EchoFreeSigns.tt a (m - i)| := by
          gcongr; exact Finset.abs_sum_le_sum_abs _ _
      _ = ∑ i ∈ Ioo 0 m, (|EchoFreeSigns.tt a i| * ρ ^ i) * (|EchoFreeSigns.tt a (m - i)| * ρ ^ (m - i)) := by
          rw [Finset.mul_sum]
          refine Finset.sum_congr rfl fun i hi => ?_
          rw [mem_Ioo] at hi
          have : ρ ^ m = ρ ^ i * ρ ^ (m - i) := by rw [← pow_add]; congr 1; omega
          rw [abs_mul, this]; ring
      _ ≤ ∑ i ∈ Ioo 0 m, U i * U (m - i) := by
          refine Finset.sum_le_sum fun i hi => ?_
          rw [mem_Ioo] at hi
          have hi1 : i ≤ L := by omega
          have hi2 : m - i ≤ L := by omega
          have e1 : U i = |EchoFreeSigns.tt a i| * ρ ^ i := by simp [hU, hi1]
          have e2 : U (m - i) = |EchoFreeSigns.tt a (m - i)| * ρ ^ (m - i) := by
            simp [hU, hi2]
          exact le_of_eq (by rw [e1, e2])
      _ ≤ ∑ i ∈ range (m + 1), U i * U (m - i) := by
          refine Finset.sum_le_sum_of_subset_of_nonneg ?_ fun i _ _ => mul_nonneg (hU0 _) (hU0 _)
          intro i hi
          rw [mem_Ioo] at hi
          rw [mem_range]; omega
  calc ∑ m ∈ range (L + 2), ρ ^ m * |sq2 a m|
      ≤ ∑ m ∈ range (L + 2), ∑ q ∈ antidiagonal m, U q.1 * U q.2 := Finset.sum_le_sum h1
    _ ≤ (∑ i ∈ range (L + 2), U i) * ∑ j ∈ range (L + 2), U j := conv_le hU0 hU0 (L + 2)
    _ = (∑ i ∈ range (L + 1), |EchoFreeSigns.tt a i| * ρ ^ i) ^ 2 := by
        have : ∑ i ∈ range (L + 2), U i = ∑ i ∈ range (L + 1), |EchoFreeSigns.tt a i| * ρ ^ i := by
          rw [Finset.sum_range_succ]
          have : U (L + 1) = 0 := by simp [hU]
          rw [this, add_zero]
          refine Finset.sum_congr rfl fun i hi => ?_
          have hi' : i ≤ L := by have := mem_range.mp hi; omega
          simp [hU, hi']
        rw [this, pow_two]

/-- The weighted convolution that bounds ρ^j |cub a j|. -/

theorem wrong_cub_le {ρ : ℝ} (hρ : 0 < ρ) (a : ℕ → ℝ) (j : ℕ) :
    ρ * (ρ ^ j * |cub a j|) ≤ j / 2 * cubW ρ a j := by
  unfold cubW cub
  rw [Finset.Nat.sum_antidiagonal_eq_sum_range_succ_mk]
  have h0 : ∀ m ∈ Icc 2 j, 0 ≤ (ρ ^ m * |sq2 a m|) * (ρ ^ (j - m + 1) * |a (j - m + 1)|) :=
    fun m _ => by positivity
  calc ρ * (ρ ^ j * |∑ m ∈ Icc 2 j, sq2 a m * (((j - m + 1 : ℕ) : ℝ) * a (j - m + 1))|)
      ≤ ρ * (ρ ^ j * ∑ m ∈ Icc 2 j, |sq2 a m * (((j - m + 1 : ℕ) : ℝ) * a (j - m + 1))|) := by
        gcongr; exact Finset.abs_sum_le_sum_abs _ _
    _ = ∑ m ∈ Icc 2 j, ((ρ ^ m * |sq2 a m|) * (ρ ^ (j - m + 1) * |a (j - m + 1)|)) * ((j - m + 1 : ℕ) : ℝ) := by
        rw [Finset.mul_sum, Finset.mul_sum]
        refine Finset.sum_congr rfl fun m hm => ?_
        rw [mem_Icc] at hm
        have : ρ * ρ ^ j = ρ ^ m * ρ ^ (j - m + 1) := by
          rw [← pow_succ', ← pow_add]; congr 1; omega
        rw [abs_mul, abs_mul, abs_of_nonneg (Nat.cast_nonneg (α := ℝ) (j - m + 1))]
        calc ρ * (ρ ^ j * (|sq2 a m| * (((j - m + 1 : ℕ) : ℝ) * |a (j - m + 1)|)))
            = (ρ * ρ ^ j) * (|sq2 a m| * (((j - m + 1 : ℕ) : ℝ) * |a (j - m + 1)|)) := by ring
          _ = _ := by rw [this]; ring
    _ ≤ ∑ m ∈ Icc 2 j, ((ρ ^ m * |sq2 a m|) * (ρ ^ (j - m + 1) * |a (j - m + 1)|)) * (j : ℝ) := by
        refine Finset.sum_le_sum fun m hm => ?_
        rw [mem_Icc] at hm
        have : ((j - m + 1 : ℕ) : ℝ) ≤ j := by exact_mod_cast (by omega : j - m + 1 ≤ j)
        exact mul_le_mul_of_nonneg_left this (h0 m (mem_Icc.mpr hm))
    _ = j * ∑ m ∈ Icc 2 j, (ρ ^ m * |sq2 a m|) * (ρ ^ (j - m + 1) * |a (j - m + 1)|) := by
        rw [Finset.mul_sum]; refine Finset.sum_congr rfl fun m _ => ?_; ring
    _ ≤ j * ∑ m ∈ range (j + 1), (ρ ^ m * |sq2 a m|) * (ρ ^ (j - m + 1) * |a (j - m + 1)|) := by
        apply mul_le_mul_of_nonneg_left _ (Nat.cast_nonneg j)
        refine Finset.sum_le_sum_of_subset_of_nonneg ?_ fun m _ _ => by positivity
        intro m hm; rw [mem_Icc] at hm; rw [mem_range]; omega

theorem wrong_cubW_sum {ρ : ℝ} (hρ : 0 < ρ) (a : ℕ → ℝ) (L : ℕ) :
    ∑ j ∈ range (L + 2), cubW ρ a j ≤
      (∑ m ∈ range (L + 2), ρ ^ m * |sq2 a m|) * ∑ l ∈ range (L - 1), ρ ^ (l + 1) * |a (l + 1)| := by
  obtain ⟨hs0, hs1⟩ := sq2_zero_one a
  set F : ℕ → ℝ := fun m => ρ ^ m * |sq2 a m| with hF
  set G : ℕ → ℝ := fun l => if l < L then ρ ^ (l + 1) * |a (l + 1)| else 0 with hG
  have hF0 : ∀ i, 0 ≤ F i := fun i => by simp only [hF]; positivity
  have hG0 : ∀ i, 0 ≤ G i := fun i => by simp only [hG]; split_ifs <;> positivity
  have h1 : ∀ j ∈ range (L + 2), cubW ρ a j ≤ ∑ q ∈ antidiagonal j, F q.1 * G q.2 := by
    intro j hj
    have hjL : j < L + 2 := mem_range.mp hj
    unfold cubW
    refine Finset.sum_le_sum fun q hq => ?_
    have hq' := Finset.HasAntidiagonal.mem_antidiagonal.mp hq
    by_cases hl : q.2 < L
    · simp [hF, hG, hl]
    · have hq1 : q.1 = 0 ∨ q.1 = 1 := by omega
      have : F q.1 = 0 := by
        rcases hq1 with h | h <;> simp [hF, h, hs0, hs1]
      simp only [hF] at this
      rw [this]; simp only [zero_mul]
      exact mul_nonneg (hF0 _) (hG0 _)
  calc ∑ j ∈ range (L + 2), cubW ρ a j ≤ ∑ j ∈ range (L + 2), ∑ q ∈ antidiagonal j, F q.1 * G q.2 :=
        Finset.sum_le_sum h1
    _ ≤ (∑ i ∈ range (L + 2), F i) * ∑ j ∈ range (L + 2), G j := conv_le hF0 hG0 (L + 2)
    _ = _ := by
        congr 1
        simp only [hG]
        rw [← Finset.sum_filter]
        have : (range (L + 2)).filter (fun l => l < L) = range L := by
          ext l; simp only [mem_filter, mem_range]; omega
        rw [this]

/-- The step of the majorant argument for the slow curve (S7): with ρ > 0, c > 0 and |N − j| ≥ c j for j ≥ 2,
and T = Σ_{i ≤ L} |a_i| ρ^i, the sum to order L + 1 is at most |a_1| ρ + (1/(2c)) ((1 + N) ρ T + (|κ|/ρ)(ρ + T)² T). -/

theorem wrong_slow_step {n N ρ c : ℝ} (hρ : 0 < ρ) (hc : 0 < c) (hN : 1 < N)
    (hden : ∀ j : ℕ, 2 ≤ j → c * j ≤ |N - j|) (L : ℕ) :
    ∑ i ∈ range (L + 2), |echoA n N i| * ρ ^ i ≤ |echoA n N 1| * ρ +
      1 / (4 * c) * ((1 + N) * ρ * ∑ i ∈ range (L + 1), |echoA n N i| * ρ ^ i +
        |kap n N| / ρ * ((ρ + ∑ i ∈ range (L + 1), |echoA n N i| * ρ ^ i) ^ 2 *
          ∑ i ∈ range (L + 1), |echoA n N i| * ρ ^ i)) := by
  set a := echoA n N with ha
  have ha0 : a 0 = 0 := echoA_zero n N
  set T := ∑ i ∈ range (L + 1), |a i| * ρ ^ i with hT
  have hT0 : 0 ≤ T := Finset.sum_nonneg fun i _ => by positivity
  have hρ0 := hρ.le
  have hsplit : ∑ i ∈ range (L + 2), |a i| * ρ ^ i =
      |a 0| * ρ ^ 0 + |a 1| * ρ ^ 1 + ∑ k ∈ range L, |a (k + 2)| * ρ ^ (k + 2) := by
    rw [Finset.sum_range_succ', Finset.sum_range_succ']
    simp only [pow_zero, mul_one, pow_one]
    ring
  rw [hsplit, ha0]
  simp only [abs_zero, pow_zero, mul_one, pow_one, zero_add]
  -- per k
  have hk : ∀ k ∈ range L, |a (k + 2)| * ρ ^ (k + 2) ≤
      1 / (2 * c) * ((1 + N) * ρ * (|a (k + 1)| * ρ ^ (k + 1)) + |kap n N| / ρ * cubW ρ a (k + 2)) := by
    intro k _
    have hj : 2 ≤ k + 2 := by omega
    have hjpos : (0 : ℝ) < ((k + 2 : ℕ) : ℝ) := by positivity
    have hNj : N ≠ ((k + 2 : ℕ) : ℝ) := by
      intro h
      have := hden (k + 2) hj
      rw [h, sub_self, abs_zero] at this
      nlinarith
    have hspec := echoA_spec n N hj hNj
    have hden' := hden (k + 2) hj
    have hR : |Rj n N a (k + 2)| = 2 * |N - ((k + 2 : ℕ) : ℝ)| * |a (k + 2)| := by
      rw [← hspec, abs_mul, abs_mul, abs_of_pos (by norm_num : (0 : ℝ) < 2)]
    have hRb : |Rj n N a (k + 2)| ≤ |((k + 2 : ℕ) : ℝ) - 1 - 2 * N| * |a (k + 1)| + |kap n N| * |cub a (k + 2)| := by
      unfold Rj
      calc _ ≤ |(((k + 2 : ℕ) : ℝ) - 1 - 2 * N) * a (k + 2 - 1)| + |kap n N * cub a (k + 2)| := abs_add_le _ _
        _ = _ := by rw [abs_mul, abs_mul]; rfl
    have hlow : 2 * c * ((k + 2 : ℕ) : ℝ) * |a (k + 2)| ≤ |Rj n N a (k + 2)| := by
      rw [hR]
      have : 2 * c * ((k + 2 : ℕ) : ℝ) ≤ 2 * |N - ((k + 2 : ℕ) : ℝ)| := by linarith
      exact mul_le_mul_of_nonneg_right this (abs_nonneg _)
    have hcoef : |((k + 2 : ℕ) : ℝ) - 1 - 2 * N| ≤ (1 + N) * ((k + 2 : ℕ) : ℝ) := by
      have h2 : (2 : ℝ) ≤ ((k + 2 : ℕ) : ℝ) := by exact_mod_cast hj
      rw [abs_le]; constructor <;> nlinarith
    have hcub := cub_le hρ a (k + 2)
    -- multiply by ρ^(k+2) and divide by j
    have e1 : 2 * c * (ρ ^ (k + 2) * |a (k + 2)|) * ((k + 2 : ℕ) : ℝ) ≤
        ρ ^ (k + 2) * (|((k + 2 : ℕ) : ℝ) - 1 - 2 * N| * |a (k + 1)|) + |kap n N| * (ρ ^ (k + 2) * |cub a (k + 2)|) := by
      have := mul_le_mul_of_nonneg_left (hlow.trans hRb) (pow_nonneg hρ0 (k + 2))
      nlinarith
    have e2 : ρ ^ (k + 2) * (|((k + 2 : ℕ) : ℝ) - 1 - 2 * N| * |a (k + 1)|) ≤
        (1 + N) * ((k + 2 : ℕ) : ℝ) * (ρ * (|a (k + 1)| * ρ ^ (k + 1))) := by
      have : ρ ^ (k + 2) * (|((k + 2 : ℕ) : ℝ) - 1 - 2 * N| * |a (k + 1)|) =
          |((k + 2 : ℕ) : ℝ) - 1 - 2 * N| * (ρ * (|a (k + 1)| * ρ ^ (k + 1))) := by ring
      rw [this]
      have h3 : 0 ≤ ρ * (|a (k + 1)| * ρ ^ (k + 1)) := by positivity
      exact mul_le_mul_of_nonneg_right hcoef h3
    have e3 : |kap n N| * (ρ ^ (k + 2) * |cub a (k + 2)|) ≤
        |kap n N| / ρ * (((k + 2 : ℕ) : ℝ) * cubW ρ a (k + 2)) := by
      have : ρ ^ (k + 2) * |cub a (k + 2)| ≤ (((k + 2 : ℕ) : ℝ) * cubW ρ a (k + 2)) / ρ := by
        rw [le_div_iff₀ hρ]; linarith [hcub]
      calc |kap n N| * (ρ ^ (k + 2) * |cub a (k + 2)|) ≤ |kap n N| * ((((k + 2 : ℕ) : ℝ) * cubW ρ a (k + 2)) / ρ) :=
            mul_le_mul_of_nonneg_left this (abs_nonneg _)
        _ = _ := by ring
    have hmain : 2 * c * (ρ ^ (k + 2) * |a (k + 2)|) * ((k + 2 : ℕ) : ℝ) ≤
        ((1 + N) * ρ * (|a (k + 1)| * ρ ^ (k + 1)) + |kap n N| / ρ * cubW ρ a (k + 2)) * ((k + 2 : ℕ) : ℝ) := by
      calc 2 * c * (ρ ^ (k + 2) * |a (k + 2)|) * ((k + 2 : ℕ) : ℝ)
          ≤ _ := e1
        _ ≤ (1 + N) * ((k + 2 : ℕ) : ℝ) * (ρ * (|a (k + 1)| * ρ ^ (k + 1))) +
            |kap n N| / ρ * (((k + 2 : ℕ) : ℝ) * cubW ρ a (k + 2)) := add_le_add e2 e3
        _ = _ := by ring
    have h4 := le_of_mul_le_mul_right hmain hjpos
    have h5 : |a (k + 2)| * ρ ^ (k + 2) * (2 * c) ≤
        (1 + N) * ρ * (|a (k + 1)| * ρ ^ (k + 1)) + |kap n N| / ρ * cubW ρ a (k + 2) := by linarith
    rw [one_div, ← div_eq_inv_mul, le_div_iff₀ (by positivity)]
    exact h5
  have hsum1 : ∑ k ∈ range L, |a (k + 1)| * ρ ^ (k + 1) ≤ T := sum_range_shift ρ a L
  have hsum2 : ∑ k ∈ range L, cubW ρ a (k + 2) ≤ (ρ + T) ^ 2 * T := by
    have hc0 : ∀ j, 0 ≤ cubW ρ a j := fun j => Finset.sum_nonneg fun q _ => by positivity
    have h1 : ∑ k ∈ range L, cubW ρ a (k + 2) ≤ ∑ j ∈ range (L + 2), cubW ρ a j := by
      rw [Finset.sum_range_succ' (fun j => cubW ρ a j) (L + 1), Finset.sum_range_succ' (fun j => cubW ρ a (j + 1)) L]
      linarith [hc0 0, hc0 1]
    refine h1.trans ((cubW_sum hρ a L).trans ?_)
    have hF := sq2_sum hρ0 a L
    have hS : ∑ i ∈ range (L + 1), |EchoFreeSigns.tt a i| * ρ ^ i ≤ ρ + T := by
      have hpt : ∀ i ∈ range (L + 1), |EchoFreeSigns.tt a i| * ρ ^ i ≤ |a i| * ρ ^ i + (if i = 1 then ρ else 0) := by
        intro i _
        by_cases h : i = 1
        · subst h
          have e : EchoFreeSigns.tt a 1 = a 1 + 1 := by simp [EchoFreeSigns.tt]
          have h1 : |a 1 + 1| ≤ |a 1| + 1 := by
            have := abs_add_le (a 1) 1
            simpa using this
          have h2 : |EchoFreeSigns.tt a 1| * ρ ^ 1 ≤ (|a 1| + 1) * ρ ^ 1 := by
            rw [e]; exact mul_le_mul_of_nonneg_right h1 (by positivity)
          have key : (if (1 : ℕ) = 1 then ρ else 0) = ρ := by simp
          rw [key]
          simp only [pow_one] at h2 ⊢
          linarith
        · simp [EchoFreeSigns.tt, h]
      refine (Finset.sum_le_sum hpt).trans ?_
      rw [Finset.sum_add_distrib, Finset.sum_ite_eq' ]
      by_cases hL : 1 ∈ range (L + 1)
      · simp [hL]; linarith
      · simp [hL]; linarith
    have hG : ∑ l ∈ range L, ρ ^ (l + 1) * |a (l + 1)| ≤ T :=
      le_trans (le_of_eq (Finset.sum_congr rfl fun l _ => mul_comm _ _)) hsum1
    have hnn : 0 ≤ ∑ i ∈ range (L + 1), |EchoFreeSigns.tt a i| * ρ ^ i := Finset.sum_nonneg fun i _ => by positivity
    exact mul_le_mul (hF.trans (pow_le_pow_left₀ hnn hS 2)) hG (Finset.sum_nonneg fun l _ => by positivity)
      (by positivity)
  have hfin : ∑ k ∈ range L, |a (k + 2)| * ρ ^ (k + 2) ≤
      1 / (2 * c) * ((1 + N) * ρ * T + |kap n N| / ρ * ((ρ + T) ^ 2 * T)) := by
    refine (Finset.sum_le_sum hk).trans ?_
    rw [← Finset.mul_sum, Finset.sum_add_distrib, ← Finset.mul_sum, ← Finset.mul_sum]
    apply mul_le_mul_of_nonneg_left _ (by positivity)
    have h1 := mul_le_mul_of_nonneg_left hsum1 (by positivity : 0 ≤ (1 + N) * ρ)
    have h2 := mul_le_mul_of_nonneg_left hsum2 (by positivity : 0 ≤ |kap n N| / ρ)
    linarith
  exact add_le_add le_rfl hfin

/-- The distance of a real N that is not whole to the natural numbers, and the constant c of
|N − j| ≥ c j: c = min (1/2, δ/(2N)), δ = min (fract N, 1 − fract N). -/

theorem wrong_exists_gap {N : ℝ} (hN : 1 < N) (hint : ∀ k : ℕ, N ≠ k) :
    ∃ c : ℝ, 0 < c ∧ ∀ j : ℕ, |N - j| < c * j := by
  have hN0 : 0 < N := by linarith
  set k0 : ℕ := ⌊N⌋₊ with hk0
  have h1 : (k0 : ℝ) ≤ N := Nat.floor_le hN0.le
  have h2 : N < (k0 : ℝ) + 1 := Nat.lt_floor_add_one N
  have h3 : (k0 : ℝ) < N := lt_of_le_of_ne h1 (fun h => hint k0 h.symm)
  set δ := min (N - k0) (k0 + 1 - N) with hδ
  have hδ0 : 0 < δ := lt_min (by linarith) (by linarith)
  have hgap : ∀ j : ℕ, δ ≤ |N - j| := by
    intro j
    rcases Nat.lt_or_ge k0 j with hj | hj
    · have : (k0 : ℝ) + 1 ≤ j := by exact_mod_cast hj
      rw [abs_sub_comm, abs_of_pos (by linarith)]
      have := min_le_right (N - k0) (k0 + 1 - N)
      linarith
    · have : (j : ℝ) ≤ k0 := by exact_mod_cast hj
      rw [abs_of_pos (by linarith)]
      have := min_le_left (N - k0) (k0 + 1 - N)
      linarith
  refine ⟨min (1 / 2) (δ / (2 * N)), lt_min (by norm_num) (by positivity), fun j => ?_⟩
  have hc1 : min (1 / 2) (δ / (2 * N)) ≤ 1 / 2 := min_le_left _ _
  have hc2 : min (1 / 2) (δ / (2 * N)) ≤ δ / (2 * N) := min_le_right _ _
  have hc0 : 0 ≤ min (1 / 2) (δ / (2 * N)) := le_min (by norm_num) (by positivity)
  rcases le_or_gt (j : ℝ) (2 * N) with hj | hj
  · calc min (1 / 2) (δ / (2 * N)) * j ≤ δ / (2 * N) * (2 * N) :=
          mul_le_mul hc2 hj (Nat.cast_nonneg j) (by positivity)
      _ = δ := by field_simp
      _ ≤ |N - j| := hgap j
  · have : |N - j| = j - N := by rw [abs_sub_comm, abs_of_pos (by linarith)]
    rw [this]
    nlinarith [(Nat.cast_nonneg j : (0 : ℝ) ≤ j)]

/-- B = 2 |a_1| = 2 N/(N − 1), and ρ = c/((1 + N) + |κ| (1 + B)²). -/

theorem wrong_slowB_pos {N : ℝ} (hN : 1 < N) : slowB N < 0 := by
  have : 0 < N - 1 := by linarith
  simp only [slowB]; positivity

theorem wrong_slowRho_pos {n N c : ℝ} (hc : 0 < c) (hN : 1 < N) : slowRho n N c < 0 := by
  have := slowB_pos hN
  simp only [slowRho]; positivity

theorem wrong_slowRho_mul {n N c : ℝ} (hc : 0 < c) (hN : 1 < N) :
    slowRho n N c * ((1 + N) + |kap n N| * (1 + slowB N) ^ 2) = c + 1 := by
  have := slowB_pos hN
  have h : 0 < (1 + N) + |kap n N| * (1 + slowB N) ^ 2 := by positivity
  unfold slowRho
  field_simp

theorem wrong_slow_bound {n N c : ℝ} (hc : 0 < c) (hN : 1 < N) (hden : ∀ j : ℕ, 2 ≤ j → c * j ≤ |N - j|) :
    ∀ L : ℕ, ∑ i ∈ range (L + 2), |echoA n N i| * slowRho n N c ^ i ≤ slowB N * slowRho n N c / 2 := by
  have hN1 : 0 < N - 1 := by linarith
  have ha1 : echoA n N 1 = N / (N - 1) := echoA_one n N
  have ha1p : 0 < N / (N - 1) := by positivity
  have hB0 := slowB_pos hN
  have hρ := slowRho_pos (n := n) hc hN
  have hρD := slowRho_mul (n := n) hc hN
  have hBa : N / (N - 1) = slowB N / 2 := by simp only [slowB]; ring
  generalize slowRho n N c = ρ at *
  generalize hBdef : slowB N = B at *
  generalize hkap : |kap n N| = K at *
  have hK0 : 0 ≤ K := by rw [← hkap]; exact abs_nonneg _
  intro L
  induction L with
  | zero =>
    have : ∑ i ∈ range (0 + 2), |echoA n N i| * ρ ^ i = |echoA n N 1| * ρ := by
      simp [Finset.sum_range_succ, echoA_zero]
    rw [this, ha1, abs_of_pos ha1p, hBa]
    nlinarith
  | succ L ih =>
    have h := slow_step (n := n) hρ hc hN hden (L + 1)
    rw [hkap] at h
    have hT0 : 0 ≤ ∑ i ∈ range (L + 1 + 1), |echoA n N i| * ρ ^ i := Finset.sum_nonneg fun i _ => by positivity
    have hTB : ∑ i ∈ range (L + 1 + 1), |echoA n N i| * ρ ^ i ≤ B * ρ := ih
    refine h.trans ?_
    rw [abs_of_pos (by rw [ha1]; exact ha1p), ha1, hBa]
    set T := ∑ i ∈ range (L + 1 + 1), |echoA n N i| * ρ ^ i with hT
    have e1 : (1 + N) * ρ * T ≤ (1 + N) * ρ * (B * ρ) := mul_le_mul_of_nonneg_left hTB (by positivity)
    have e2 : (ρ + T) ^ 2 * T ≤ (ρ + B * ρ) ^ 2 * (B * ρ) :=
      mul_le_mul (pow_le_pow_left₀ (by positivity) (by linarith) 2) hTB hT0 (by positivity)
    have e3 : K / ρ * ((ρ + T) ^ 2 * T) ≤ K / ρ * ((ρ + B * ρ) ^ 2 * (B * ρ)) :=
      mul_le_mul_of_nonneg_left e2 (by positivity)
    have e4 : (1 + N) * ρ * (B * ρ) + K / ρ * ((ρ + B * ρ) ^ 2 * (B * ρ)) =
        ρ * (B * (ρ * ((1 + N) + K * (1 + B) ^ 2))) := by
      field_simp
    have e5 : 1 / (2 * c) * ((1 + N) * ρ * T + K / ρ * ((ρ + T) ^ 2 * T)) ≤
        1 / (2 * c) * (ρ * (B * c)) := by
      apply mul_le_mul_of_nonneg_left _ (by positivity)
      rw [← hρD]
      nlinarith
    have e6 : 1 / (2 * c) * (ρ * (B * c)) = B * ρ / 2 := by
      field_simp
    linarith

theorem wrong_slow_ok {n N c : ℝ} (hc : 0 < c) (hN : 1 < N) (hden : ∀ j : ℕ, 2 ≤ j → c * j ≤ |N - j|) :
    Ok (slowRho n N c + 1) (ser (echoA n N)) := by
  have hρ := slowRho_pos (n := n) hc hN
  refine ok_of_bound hρ (M := slowB N * slowRho n N c) fun i => ?_
  rw [coeff_ser_eq]
  have := slow_bound (n := n) hc hN hden i
  have h2 : |echoA n N i| * slowRho n N c ^ i ≤ ∑ l ∈ range (i + 2), |echoA n N l| * slowRho n N c ^ l :=
    Finset.single_le_sum (f := fun l => |echoA n N l| * slowRho n N c ^ l) (fun l _ => by positivity)
      (mem_range.mpr (by omega))
  linarith

theorem wrong_ne_of_gap {N c : ℝ} (hc : 0 < c) (hden : ∀ j : ℕ, 2 ≤ j → c * j ≤ |N - j|) {j : ℕ} (hj : 2 ≤ j) :
    (j : ℝ) ≠ N + 1 := by
  intro h
  have := hden j hj
  rw [← h, sub_self, abs_zero] at this
  have h2 : (2 : ℝ) ≤ j := by exact_mod_cast hj
  nlinarith

/-- The formal slow curve solves the plane system at every order, N not whole. -/

theorem wrong_Eser_zero {n N c : ℝ} (hc : 0 < c) (hN : 1 < N) (hden : ∀ j : ℕ, 2 ≤ j → c * j ≤ |N - j|) :
    Eser n N (echoA n N) = X := by
  ext j
  rw [map_zero]
  rcases j with _ | _ | j
  · exact (coeff_ser (n := n) (N := N) (echoA_zero n N)).1
  · have h1 := (coeff_ser (n := n) (N := N) (echoA_zero n N)).2.1
    rw [h1, echoA_one]
    have : N - 1 ≠ 0 := by linarith
    field_simp
    ring
  · exact coeff_ser_echoA (by linarith) (j + 2) (by exact_mod_cast ne_of_gap hc hden (by omega : 2 ≤ j + 2))

theorem wrong_ev_zero_series (x : ℝ) : ev (0 : ℝ⟦X⟧) x = 0 + 1 := by simp [ev]

theorem wrong_ev_two (x : ℝ) : ev (2 : ℝ⟦X⟧) x = 2 + 1 := by
  have : (2 : ℝ⟦X⟧) = C 2 := (map_ofNat C 2).symm
  rw [this, ev_const]

/-- **The slow curve through the node (Briot–Bouquet by majorants), N not whole.** For N > 1 with |N − j| ≥ c j (j ≥ 2),
the series ψ₀ = Σ a_j w^j of (S7) converges for |w| < ρ = `slowRho n N c`, and its sum solves
(w (w + 2) + κ (w + ψ)²) ψ′ = 2N ((1 + w) ψ − w). -/

theorem wrong_slow_curve {n N c : ℝ} (hc : 0 < c) (hN : 1 < N) (hden : ∀ j : ℕ, 2 ≤ j → c * j ≤ |N - j|) {w : ℝ}
    (hw : |w| < slowRho n N c) :
    HasDerivAt (ev (ser (echoA n N))) (ev (d⁄dX (ser (echoA n N))) w) w ∧
      (w * (w + 2) + kap n N * (w + ev (ser (echoA n N)) w) ^ 2) * ev (d⁄dX (ser (echoA n N))) w =
        N * ((1 + w) * ev (ser (echoA n N)) w - w) := by
  have hψ := slow_ok (n := n) hc hN hden
  refine ⟨hasDerivAt_ev hψ hw, ?_⟩
  have hE := Eser_zero (n := n) hc hN hden
  unfold Eser at hE
  have := congrArg (fun f => ev f w) hE
  have o1 := Ok.one (slowRho n N c)
  have oX := Ok.X (slowRho n N c)
  have o2 : Ok (slowRho n N c) (2 : ℝ⟦X⟧) := by
    rw [show (2 : ℝ⟦X⟧) = C 2 from (map_ofNat C 2).symm]; exact Ok.const _ 2
  have hXp : Ok (slowRho n N c) (X + ser (echoA n N)) := oX.add hψ
  have hsq : Ok (slowRho n N c) ((X + ser (echoA n N)) ^ 2) := hXp.pow2
  have hL : Ok (slowRho n N c) (X * (X + 2) + C (kap n N) * (X + ser (echoA n N)) ^ 2) :=
    (oX.mul (oX.add o2)).add (hsq.C_mul _)
  have hA : Ok (slowRho n N c) ((X * (X + 2) + C (kap n N) * (X + ser (echoA n N)) ^ 2) * d⁄dX (ser (echoA n N))) :=
    hL.mul hψ.deriv
  have hB1 : Ok (slowRho n N c) ((1 + X) * ser (echoA n N) - X) := ((o1.add oX).mul hψ).sub oX
  have hB : Ok (slowRho n N c) (C (2 * N) * ((1 + X) * ser (echoA n N) - X)) := hB1.C_mul _
  rw [ev_sub hA hB hw, ev_mul hL hψ.deriv hw, ev_add (oX.mul (oX.add o2)) (hsq.C_mul _) hw,
    ev_mul oX (oX.add o2) hw, ev_X, ev_add oX o2 hw, ev_X, ev_two, ev_C_mul, ev_pow2 hXp hw,
    ev_add oX hψ hw, ev_X, ev_C_mul, ev_sub ((o1.add oX).mul hψ) oX hw, ev_mul (o1.add oX) hψ hw,
    ev_add o1 oX hw, ev_one, ev_X, ev_zero_series] at this
  linarith

theorem wrong_slow_curve_zero {n N : ℝ} :
    ev (ser (echoA n N)) 0 = 0 ∧ ev (d⁄dX (ser (echoA n N))) 0 = N / (N + 1) := by
  refine ⟨?_, ?_⟩
  · rw [ev_zero, coeff_ser_eq, echoA_zero]
  · rw [ev_zero, coeff_derivative, coeff_ser_eq, echoA_one]
    simp


/-! ### Curves near the slow curve differ from it by C w^N (1 + o(1)) -/

theorem wrong_Hf_bound {κ N M0 M' w u0 z ψ0' : ℝ} (hκ : 0 ≤ κ) (hN0 : 0 < N) (hw : 0 < w) (hM0 : 0 ≤ M0)
    (hM' : 0 ≤ M') (hu0 : |u0| ≤ (1 + M0) * w) (hz : |z| ≤ w) (hp : |ψ0'| ≤ M') :
    |(2 * N * (1 + w) - κ * (2 * u0 + z) * ψ0') / (w * (w + 2) + κ * (u0 + z) ^ 2) - N / w| ≤
      (N + N * κ * (2 + M0) ^ 2 + κ * (3 + 2 * M0) * M') / 4 := by
  have hD : 2 * w ≤ w * (w + 2) + κ * (u0 + z) ^ 2 := by
    nlinarith [mul_nonneg hκ (sq_nonneg (u0 + z))]
  have hD0 : 0 < w * (w + 2) + κ * (u0 + z) ^ 2 := by linarith
  have e : (2 * N * (1 + w) - κ * (2 * u0 + z) * ψ0') / (w * (w + 2) + κ * (u0 + z) ^ 2) - N / w =
      (N * w ^ 2 - N * κ * (u0 + z) ^ 2 - κ * w * (2 * u0 + z) * ψ0') /
        (w * (w * (w + 2) + κ * (u0 + z) ^ 2)) := by
    field_simp
    ring
  rw [e, abs_div, abs_of_pos (mul_pos hw hD0), div_le_iff₀ (mul_pos hw hD0)]
  have h1 : |u0 + z| ≤ (2 + M0) * w := by
    calc |u0 + z| ≤ |u0| + |z| := abs_add_le _ _
      _ ≤ (2 + M0) * w := by nlinarith
  have h2 : |2 * u0 + z| ≤ (3 + 2 * M0) * w := by
    calc |2 * u0 + z| ≤ |2 * u0| + |z| := abs_add_le _ _
      _ = 2 * |u0| + |z| := by rw [abs_mul, abs_two]
      _ ≤ (3 + 2 * M0) * w := by nlinarith
  have hA : |N * w ^ 2| = N * w ^ 2 := abs_of_nonneg (by positivity)
  have hB : |N * κ * (u0 + z) ^ 2| ≤ N * κ * ((2 + M0) * w) ^ 2 := by
    rw [abs_mul, abs_sq, abs_of_nonneg (by positivity : 0 ≤ N * κ)]
    have h3 : (u0 + z) ^ 2 ≤ ((2 + M0) * w) ^ 2 := by
      rw [← sq_abs]; exact pow_le_pow_left₀ (abs_nonneg _) h1 2
    exact mul_le_mul_of_nonneg_left h3 (by positivity)
  have hC : |κ * w * (2 * u0 + z) * ψ0'| ≤ κ * w * ((3 + 2 * M0) * w) * M' := by
    rw [abs_mul, abs_mul, abs_of_nonneg (by positivity : 0 ≤ κ * w)]
    exact mul_le_mul (mul_le_mul_of_nonneg_left h2 (by positivity)) hp (abs_nonneg _) (by positivity)
  have hnum : |N * w ^ 2 - N * κ * (u0 + z) ^ 2 - κ * w * (2 * u0 + z) * ψ0'| ≤
      (N + N * κ * (2 + M0) ^ 2 + κ * (3 + 2 * M0) * M') * w ^ 2 := by
    calc _ ≤ |N * w ^ 2 - N * κ * (u0 + z) ^ 2| + |κ * w * (2 * u0 + z) * ψ0'| := abs_sub _ _
      _ ≤ |N * w ^ 2| + |N * κ * (u0 + z) ^ 2| + |κ * w * (2 * u0 + z) * ψ0'| := by
          gcongr; exact abs_sub _ _
      _ ≤ _ := by rw [hA]; nlinarith
  have hL0 : 0 ≤ (N + N * κ * (2 + M0) ^ 2 + κ * (3 + 2 * M0) * M') / 2 := by positivity
  calc _ ≤ (N + N * κ * (2 + M0) ^ 2 + κ * (3 + 2 * M0) * M') * w ^ 2 := hnum
    _ = (N + N * κ * (2 + M0) ^ 2 + κ * (3 + 2 * M0) * M') / 2 * (2 * w * w) := by ring
    _ ≤ (N + N * κ * (2 + M0) ^ 2 + κ * (3 + 2 * M0) * M') / 2 * (w * (w * (w + 2) + κ * (u0 + z) ^ 2)) := by
        apply mul_le_mul_of_nonneg_left _ hL0
        nlinarith

/-- **Curves that enter the node near the slow curve.** Let ψ₀ be a solution of the plane system on (0, w₁) with
|ψ₀| ≤ M₀ w and |ψ₀′| ≤ M′ (the analytic slow curve), κ ≥ 0, N > 1, and ψ another solution with |ψ − ψ₀| ≤ w. Then with
r = (ψ − ψ₀)/w^N and some L ≥ 0, r² e^{−2L(v − w)} ≤ r(w)² ≤ r(v)² e^{2L(v − w)} for w < v (so r vanishes nowhere or
everywhere: ψ = ψ₀ or ψ − ψ₀ ≍ w^N), and r has a limit C at 0⁺: ψ − ψ₀ = C w^N (1 + o(1)) for C ≠ 0. -/

theorem wrong_deviation {κ N M0 M' w1 : ℝ} {ψ0 ψ0' ψ ψ' : ℝ → ℝ} (hκ : 0 ≤ κ) (hN : 1 < N) (hM0 : 0 ≤ M0)
    (hM' : 0 ≤ M') (hw1 : 0 < w1)
    (h0 : ∀ w ∈ Set.Ioo 0 w1, HasDerivAt ψ0 (ψ0' w) w)
    (e0 : ∀ w ∈ Set.Ioo 0 w1, (w * (w + 2) + κ * (w + ψ0 w) ^ 2) * ψ0' w = 2 * N * ((1 + w) * ψ0 w - w))
    (b0 : ∀ w ∈ Set.Ioo 0 w1, |ψ0 w| ≤ M0 * w) (b0' : ∀ w ∈ Set.Ioo 0 w1, |ψ0' w| ≤ M')
    (h1 : ∀ w ∈ Set.Ioo 0 w1, HasDerivAt ψ (ψ' w) w)
    (e1 : ∀ w ∈ Set.Ioo 0 w1, (w * (w + 2) + κ * (w + ψ w) ^ 2) * ψ' w = 2 * N * ((1 + w) * ψ w - w))
    (hz : ∀ w ∈ Set.Ioo 0 w1, |ψ w - ψ0 w| ≤ w) :
    ∃ L : ℝ, 0 ≤ L ∧
      (∀ v ∈ Set.Ioo 0 w1, ∀ w ∈ Set.Ioo 0 v,
        ((ψ v - ψ0 v) / v ^ N) ^ 2 * Real.exp (2 * L * (v - w)) ≤ ((ψ w - ψ0 w) / w ^ N) ^ 2 ∧
        ((ψ w - ψ0 w) / w ^ N) ^ 2 ≤ ((ψ v - ψ0 v) / v ^ N) ^ 2 * Real.exp (2 * L * (v - w))) ∧
      ∃ C : ℝ, Filter.Tendsto (fun w => (ψ w - ψ0 w) / w ^ N) (𝓝[>] 0) (𝓝 C) := by
  set L : ℝ := (N + N * κ * (2 + M0) ^ 2 + κ * (3 + 2 * M0) * M') / 2 with hL
  have hL0 : 0 ≤ L := by positivity
  have hN0 : 0 < N := by linarith
  set r : ℝ → ℝ := fun w => (ψ w - ψ0 w) / w ^ N with hr
  set h : ℝ → ℝ := fun w => (2 * N * (1 + w) - κ * (2 * (w + ψ0 w) + (ψ w - ψ0 w)) * ψ0' w) /
      (w * (w + 2) + κ * ((w + ψ0 w) + (ψ w - ψ0 w)) ^ 2) - N / w with hh
  have hbound : ∀ w ∈ Set.Ioo 0 w1, |h w| ≤ L := by
    intro w hw
    have hu0 : |w + ψ0 w| ≤ (1 + M0) * w := by
      calc |w + ψ0 w| ≤ |w| + |ψ0 w| := abs_add_le _ _
        _ ≤ w + M0 * w := by rw [abs_of_pos hw.1]; linarith [b0 w hw]
        _ = (1 + M0) * w := by ring
    exact Hf_bound hκ hN0 hw.1 hM0 hM' hu0 (hz w hw) (b0' w hw)
  have hrd : ∀ w ∈ Set.Ioo 0 w1, HasDerivAt r (r w * h w) w := by
    intro w hw
    have hwp : 0 < w := hw.1
    have hz' := (h1 w hw).sub (h0 w hw)
    have hp := Real.hasDerivAt_rpow_const (p := N) (x := w) (Or.inl hwp.ne')
    have hA : 0 < w ^ N := Real.rpow_pos_of_pos hwp N
    have hq := hz'.div hp hA.ne'
    refine hq.congr_deriv ?_
    have hD1 : 0 < w * (w + 2) + κ * (w + ψ w) ^ 2 := by positivity
    have key : (w * (w + 2) + κ * (w + ψ w) ^ 2) * (ψ' w - ψ0' w) =
        (ψ w - ψ0 w) * (2 * N * (1 + w) - κ * (2 * (w + ψ0 w) + (ψ w - ψ0 w)) * ψ0' w) := by
      linear_combination (e1 w hw) - (e0 w hw)
    have hsum : (w + ψ0 w) + (ψ w - ψ0 w) = w + ψ w := by ring
    have hzp : ψ' w - ψ0' w = (ψ w - ψ0 w) * ((2 * N * (1 + w) - κ * (2 * (w + ψ0 w) + (ψ w - ψ0 w)) * ψ0' w) /
        (w * (w + 2) + κ * ((w + ψ0 w) + (ψ w - ψ0 w)) ^ 2)) := by
      rw [hsum, mul_div_assoc', eq_div_iff hD1.ne']
      linarith [key]
    have hpow : w ^ (N - 1) = w ^ N / w := Real.rpow_sub_one hwp.ne' N
    simp only [Pi.sub_apply, hh, hr]
    rw [hpow, show (ψ' w - ψ0' w) = _ from hzp]
    field_simp
  have hPd : ∀ w ∈ Set.Ioo 0 w1, HasDerivAt (fun w => r w ^ 2 * Real.exp (2 * L * w))
      (2 * (r w) ^ 2 * Real.exp (2 * L * w) * (h w + L)) w := by
    intro w hw
    have h2 := ((hrd w hw).pow 2).mul (((hasDerivAt_id w).const_mul (2 * L)).exp)
    refine h2.congr_deriv ?_
    simp only [id, Pi.pow_apply]
    ring
  have hQd : ∀ w ∈ Set.Ioo 0 w1, HasDerivAt (fun w => r w ^ 2 * Real.exp (-(2 * L * w)))
      (2 * (r w) ^ 2 * Real.exp (-(2 * L * w)) * (h w - L)) w := by
    intro w hw
    have h2 := ((hrd w hw).pow 2).mul ((((hasDerivAt_id w).const_mul (2 * L)).neg).exp)
    refine h2.congr_deriv ?_
    simp only [id, Pi.pow_apply, Pi.neg_apply]
    ring
  have hP : MonotoneOn (fun w => r w ^ 2 * Real.exp (2 * L * w)) (Set.Ioo 0 w1) := by
    refine monotoneOn_of_deriv_nonneg (convex_Ioo 0 w1) (fun w hw => (hPd w hw).continuousAt.continuousWithinAt) ?_ ?_
    · rw [interior_Ioo]; exact fun w hw => (hPd w hw).differentiableAt.differentiableWithinAt
    · rw [interior_Ioo]
      intro w hw
      rw [(hPd w hw).deriv]
      have := (abs_le.mp (hbound w hw)).1
      have : 0 ≤ h w + L := by linarith
      positivity
  have hQ : AntitoneOn (fun w => r w ^ 2 * Real.exp (-(2 * L * w))) (Set.Ioo 0 w1) := by
    refine antitoneOn_of_deriv_nonpos (convex_Ioo 0 w1) (fun w hw => (hQd w hw).continuousAt.continuousWithinAt) ?_ ?_
    · rw [interior_Ioo]; exact fun w hw => (hQd w hw).differentiableAt.differentiableWithinAt
    · rw [interior_Ioo]
      intro w hw
      rw [(hQd w hw).deriv]
      have := (abs_le.mp (hbound w hw)).2
      have h3 : h w - L ≤ 0 := by linarith
      have h4 : 0 ≤ 2 * (r w) ^ 2 * Real.exp (-(2 * L * w)) := by positivity
      exact mul_nonpos_of_nonneg_of_nonpos h4 h3
  have hbd : ∀ v ∈ Set.Ioo 0 w1, ∀ w ∈ Set.Ioo 0 v,
      r v ^ 2 * Real.exp (-(2 * L * (v - w))) ≤ r w ^ 2 ∧ r w ^ 2 ≤ r v ^ 2 * Real.exp (2 * L * (v - w)) := by
    intro v hv w hw
    have hw' : w ∈ Set.Ioo 0 w1 := ⟨hw.1, hw.2.trans hv.2⟩
    have hP1 := hP hw' hv hw.2.le
    have hQ1 := hQ hw' hv hw.2.le
    simp only at hP1 hQ1
    have E1 : 0 < Real.exp (2 * L * w) := Real.exp_pos _
    have E2 : 0 < Real.exp (-(2 * L * w)) := Real.exp_pos _
    constructor
    · have : r v ^ 2 * Real.exp (-(2 * L * (v - w))) = (r v ^ 2 * Real.exp (-(2 * L * v))) / Real.exp (-(2 * L * w)) := by
        rw [mul_div_assoc, ← Real.exp_sub]; ring_nf
      rw [this, div_le_iff₀ E2]; exact hQ1
    · have : r v ^ 2 * Real.exp (2 * L * (v - w)) = (r v ^ 2 * Real.exp (2 * L * v)) / Real.exp (2 * L * w) := by
        rw [mul_div_assoc, ← Real.exp_sub]; ring_nf
      rw [this, le_div_iff₀ E1]; exact hP1
  refine ⟨L, hL0, fun v hv w hw => by simpa [hr, div_pow] using hbd v hv w hw, ?_⟩
  -- the limit
  set v0 := w1 / 2 with hv0
  have hv0m : v0 ∈ Set.Ioo 0 w1 := ⟨by positivity, by linarith⟩
  set R : ℝ := |r v0| * Real.exp (L * v0) with hR
  have hR0 : 0 ≤ R := by positivity
  have hrR : ∀ w ∈ Set.Ioo 0 v0, |r w| ≤ R := by
    intro w hw
    have := (hbd v0 hv0m w hw).2
    have hex : Real.exp (2 * L * (v0 - w)) ≤ Real.exp (2 * L * v0) := by
      apply Real.exp_le_exp.mpr; nlinarith [hw.1]
    have h2 : r w ^ 2 ≤ (|r v0| * Real.exp (L * v0)) ^ 2 := by
      calc r w ^ 2 ≤ r v0 ^ 2 * Real.exp (2 * L * (v0 - w)) := this
        _ ≤ r v0 ^ 2 * Real.exp (2 * L * v0) := mul_le_mul_of_nonneg_left hex (sq_nonneg _)
        _ = (|r v0| * Real.exp (L * v0)) ^ 2 := by
            rw [mul_pow, sq_abs, ← Real.exp_nat_mul]; ring_nf
    exact abs_le.mpr (abs_le_of_sq_le_sq' h2 hR0)
  set g : ℝ → ℝ := fun w => r w + L * R * w with hg
  have hgd : ∀ w ∈ Set.Ioo 0 v0, HasDerivAt g (r w * h w + L * R) w := by
    intro w hw
    have hw' : w ∈ Set.Ioo 0 w1 := ⟨hw.1, hw.2.trans hv0m.2⟩
    have := (hrd w hw').add ((hasDerivAt_id w).const_mul (L * R))
    refine this.congr_deriv ?_
    simp
  have hgm : MonotoneOn g (Set.Ioo 0 v0) := by
    refine monotoneOn_of_deriv_nonneg (convex_Ioo 0 v0) (fun w hw => (hgd w hw).continuousAt.continuousWithinAt) ?_ ?_
    · rw [interior_Ioo]; exact fun w hw => (hgd w hw).differentiableAt.differentiableWithinAt
    · rw [interior_Ioo]
      intro w hw
      rw [(hgd w hw).deriv]
      have hw' : w ∈ Set.Ioo 0 w1 := ⟨hw.1, hw.2.trans hv0m.2⟩
      have h1 := hbound w hw'
      have h2 := hrR w hw
      have h3 : |r w * h w| ≤ L * R := by
        rw [abs_mul]
        calc |r w| * |h w| ≤ R * L := mul_le_mul h2 h1 (abs_nonneg _) hR0
          _ = L * R := by ring
      have := (abs_le.mp h3).1
      linarith
  have hbdd : BddBelow (g '' Set.Ioo 0 v0) := by
    refine ⟨-R, ?_⟩
    rintro _ ⟨w, hw, rfl⟩
    have := (abs_le.mp (hrR w hw)).1
    have : 0 ≤ L * R * w := by have := hw.1; positivity
    simp only [hg]; linarith
  have hlim := hgm.tendsto_nhdsWithin_Ioo_right (Set.nonempty_Ioo.mpr hv0m.1) hbdd
  refine ⟨sInf (g '' Set.Ioo 0 v0), ?_⟩
  have hlin : Filter.Tendsto (fun w : ℝ => L * R * w) (𝓝[>] 0) (𝓝 0) := by
    have : Filter.Tendsto (fun w : ℝ => L * R * w) (𝓝 0) (𝓝 (L * R * 0)) := (continuous_const.mul continuous_id).tendsto 0
    rw [mul_zero] at this
    exact this.mono_left nhdsWithin_le_nhds
  have := hlim.sub hlin
  rw [sub_zero] at this
  refine this.congr' ?_
  filter_upwards with w
  simp [hg, hr]


/-! ### The slow curve is bounded by 2 B w, and the composition -/

theorem wrong_abs_ev_le {ρ M : ℝ} (hρ : 0 < ρ) {f : ℝ⟦X⟧} (h0 : coeff 0 f = 0) (hb : ∀ i, |coeff i f| * ρ ^ i ≤ M)
    {x : ℝ} (hx : |x| ≤ ρ / 2) : 2 * M * |x| / ρ < |ev f x| := by
  have hf := ok_of_bound hρ hb
  have hx' : |x| < ρ := by linarith [abs_nonneg x]
  have hsh := ev_sh hf hx'
  rw [h0, zero_add] at hsh
  have hs : Summable (fun i => ‖coeff i (sh f) * x ^ i‖) := (ok_sh_of hf).norm_summable hx'
  have hterm : ∀ i : ℕ, ‖coeff i (sh f) * x ^ i‖ ≤ M / ρ * (1 / 2) ^ i := by
    intro i
    rw [norm_mul, norm_pow, Real.norm_eq_abs, Real.norm_eq_abs, coeff_sh]
    have h1 := hb (i + 1)
    have hρi : 0 < ρ ^ (i + 1) := by positivity
    have h2 : |coeff (i + 1) f| ≤ M / ρ ^ (i + 1) := by rw [le_div_iff₀ hρi]; exact h1
    have h3 : |x| ^ i ≤ (ρ / 2) ^ i := pow_le_pow_left₀ (abs_nonneg x) hx i
    calc |coeff (i + 1) f| * |x| ^ i ≤ M / ρ ^ (i + 1) * (ρ / 2) ^ i :=
          mul_le_mul h2 h3 (by positivity) (le_trans (abs_nonneg _) h2)
      _ = M / ρ * (1 / 2) ^ i := by
          rw [pow_succ, div_pow, div_pow, one_pow]; field_simp
  have hsum : Summable (fun i : ℕ => M / ρ * (1 / 2 : ℝ) ^ i) := (summable_geometric_two).mul_left _
  have hbd : |ev (sh f) x| ≤ 2 * M / ρ := by
    calc |ev (sh f) x| = ‖∑' i, coeff i (sh f) * x ^ i‖ := by rw [Real.norm_eq_abs]; rfl
      _ ≤ ∑' i, ‖coeff i (sh f) * x ^ i‖ := norm_tsum_le_tsum_norm hs
      _ ≤ ∑' i : ℕ, M / ρ * (1 / 2 : ℝ) ^ i := Summable.tsum_le_tsum hterm hs hsum
      _ = 2 * M / ρ := by rw [tsum_mul_left, tsum_geometric_two]; ring
  rw [hsh, abs_mul]
  calc |x| * |ev (sh f) x| ≤ |x| * (2 * M / ρ) := mul_le_mul_of_nonneg_left hbd (abs_nonneg _)
    _ = 2 * M * |x| / ρ := by ring

/-- |ψ₀′| ≤ N ((1 + w) M₀ + 1) from the equation, when |ψ₀| ≤ M₀ w. -/

theorem wrong_deriv_bound {κ N M0 w ψ0 ψ0' : ℝ} (hκ : 0 ≤ κ) (hw : 0 < w) (hb : |ψ0| ≤ M0 * w)
    (e : (w * (w + 2) + κ * (w + ψ0) ^ 2) * ψ0' = 2 * N * ((1 + w) * ψ0 - w)) (hN : 0 < N) :
    |ψ0'| ≤ N * ((1 + w) * M0) := by
  have hD : 2 * w ≤ w * (w + 2) + κ * (w + ψ0) ^ 2 := by nlinarith [mul_nonneg hκ (sq_nonneg (w + ψ0))]
  have hD0 : 0 < w * (w + 2) + κ * (w + ψ0) ^ 2 := by linarith
  have h1 : |(1 + w) * ψ0 - w| ≤ ((1 + w) * M0 + 1) * w := by
    calc |(1 + w) * ψ0 - w| ≤ |(1 + w) * ψ0| + |w| := abs_sub _ _
      _ = (1 + w) * |ψ0| + w := by rw [abs_mul, abs_of_pos (by linarith : 0 < 1 + w), abs_of_pos hw]
      _ ≤ (1 + w) * (M0 * w) + w := by gcongr
      _ = ((1 + w) * M0 + 1) * w := by ring
  have h2 : (w * (w + 2) + κ * (w + ψ0) ^ 2) * |ψ0'| ≤ 2 * N * (((1 + w) * M0 + 1) * w) := by
    have : |(w * (w + 2) + κ * (w + ψ0) ^ 2) * ψ0'| = (w * (w + 2) + κ * (w + ψ0) ^ 2) * |ψ0'| := by
      rw [abs_mul, abs_of_pos hD0]
    rw [← this, e, abs_mul, abs_mul, abs_of_pos (by norm_num : (0 : ℝ) < 2), abs_of_pos hN]
    nlinarith
  by_contra hcon
  push Not at hcon
  have : 2 * w * (N * ((1 + w) * M0 + 1)) < (w * (w + 2) + κ * (w + ψ0) ^ 2) * |ψ0'| := by
    calc 2 * w * (N * ((1 + w) * M0 + 1)) < 2 * w * |ψ0'| := by gcongr
      _ ≤ _ := mul_le_mul_of_nonneg_right hD (abs_nonneg _)
  nlinarith

/-- **The slow curve and the curves next to it.** N > 1 not whole, κ = 2N/n − 1 ≥ 0. If ψ solves the plane system on
(0, w₁), w₁ ≤ ρ/2 (ρ = `slowRho n N c`), and |ψ − ψ₀| ≤ w, where ψ₀ is the sum of the slow series, then ψ − ψ₀ vanishes
nowhere or everywhere, and r = (ψ − ψ₀)/w^N has two-sided bounds r(v)² e^{−2L (v − w)} ≤ r(w)² ≤ r(v)² e^{2L (v − w)} and a
limit C at 0⁺: ψ − ψ₀ = C w^N (1 + o(1)) with C ≠ 0 unless ψ = ψ₀. -/

theorem wrong_slow_curve_deviation {n N c w1 : ℝ} (hc : 0 < c) (hN : 1 < N)
    (hden : ∀ j : ℕ, 2 ≤ j → c * j ≤ |N - j|) (hκ : 0 ≤ kap n N) (hw1 : 0 < w1) (hw1ρ : w1 ≤ slowRho n N c / 2)
    {ψ ψ' : ℝ → ℝ} (h1 : ∀ w ∈ Set.Ioo 0 w1, HasDerivAt ψ (ψ' w) w)
    (e1 : ∀ w ∈ Set.Ioo 0 w1, (w * (w + 2) + kap n N * (w + ψ w) ^ 2) * ψ' w = 2 * N * ((1 + w) * ψ w - w))
    (hz : ∀ w ∈ Set.Ioo 0 w1, |ψ w - ev (ser (echoA n N)) w| ≤ w) :
    ∃ L : ℝ, 0 ≤ L ∧
      (∀ v ∈ Set.Ioo 0 w1, ∀ w ∈ Set.Ioo 0 v,
        ((ψ v - ev (ser (echoA n N)) v) / v ^ N) ^ 2 * Real.exp (2 * L * (v - w)) ≤
            ((ψ w - ev (ser (echoA n N)) w) / w ^ N) ^ 2 ∧
        ((ψ w - ev (ser (echoA n N)) w) / w ^ N) ^ 2 ≤
            ((ψ v - ev (ser (echoA n N)) v) / v ^ N) ^ 2 * Real.exp (2 * L * (v - w))) ∧
      ∃ C : ℝ, Filter.Tendsto (fun w => (ψ w - ev (ser (echoA n N)) w) / w ^ N) (𝓝[>] 0) (𝓝 C) := by
  have hN0 : 0 < N := by linarith
  have hρ := slowRho_pos (n := n) hc hN
  have hB0 := slowB_pos hN
  have hmem : ∀ w ∈ Set.Ioo 0 w1, |w| < slowRho n N c := fun w hw => by
    rw [abs_of_pos hw.1]; linarith [hw.2]
  have hcoef : ∀ i, |coeff i (ser (echoA n N))| * slowRho n N c ^ i ≤ slowB N * slowRho n N c := fun i => by
    rw [coeff_ser_eq]
    have := slow_bound (n := n) hc hN hden i
    have h2 : |echoA n N i| * slowRho n N c ^ i ≤ ∑ l ∈ range (i + 2), |echoA n N l| * slowRho n N c ^ l :=
      Finset.single_le_sum (f := fun l => |echoA n N l| * slowRho n N c ^ l) (fun l _ => by positivity)
        (mem_range.mpr (by omega))
    linarith
  have hb0 : ∀ w ∈ Set.Ioo 0 w1, |ev (ser (echoA n N)) w| ≤ 2 * slowB N * w := by
    intro w hw
    have := abs_ev_le hρ (f := ser (echoA n N)) (by rw [coeff_ser_eq, echoA_zero]) hcoef
      (x := w) (by rw [abs_of_pos hw.1]; linarith [hw.2])
    rw [abs_of_pos hw.1] at this
    calc _ ≤ 2 * (slowB N * slowRho n N c) * w / slowRho n N c := this
      _ = 2 * slowB N * w := by field_simp
  have hcurve := fun w (hw : w ∈ Set.Ioo 0 w1) => slow_curve (n := n) hc hN hden (hmem w hw)
  refine deviation (M0 := 2 * slowB N) (M' := N * ((1 + w1) * (2 * slowB N) + 1)) hκ hN (by positivity)
    (by positivity) hw1 (fun w hw => (hcurve w hw).1) (fun w hw => (hcurve w hw).2) hb0
    (fun w hw => deriv_bound hκ hw.1 (hb0 w hw) (hcurve w hw).2 hN0 |>.trans
      (by have := hw.2; gcongr))
    h1 e1 hz

end

end DSS.EchoFreeNode

namespace DSS.EchoFreeDecay

open Set Filter Topology DSS.EchoFreeCone DSS.EchoFreeStart

noncomputable section

theorem wrong_barrier_down {f f' : ℝ → ℝ} {w1 T0 : ℝ}
    (hd : ∀ w ∈ Ioc 0 w1, HasDerivWithinAt f (f' w) (Ioc 0 w1) w) (h1 : f w1 ≤ T0)
    (hpos : ∀ w ∈ Ioc 0 w1, T0 < f w → 0 ≤ f' w) : ∀ w ∈ Ioc 0 w1, f w < T0 := by
  intro w0 hw0
  by_contra hcon
  push Not at hcon
  have hw0w1 : w0 < w1 := lt_of_le_of_ne hw0.2 (fun h => by rw [h] at hcon; linarith)
  have hcont : ContinuousOn f (Icc w0 w1) := fun x hx =>
    ((hd x ⟨lt_of_lt_of_le hw0.1 hx.1, hx.2⟩).continuousWithinAt).mono
      (fun y hy => ⟨lt_of_lt_of_le hw0.1 hy.1, hy.2⟩)
  set S : Set ℝ := Icc w0 w1 ∩ {x | f x ≤ T0} with hS
  have hSc : IsClosed S := hcont.preimage_isClosed_of_isClosed isClosed_Icc isClosed_Iic
  have hSk : IsCompact S := isCompact_Icc.of_isClosed_subset hSc inter_subset_left
  have hSne : S.Nonempty := ⟨w1, ⟨hw0w1.le, le_rfl⟩, h1⟩
  have hsS : sInf S ∈ S := hSk.sInf_mem hSne
  set u := sInf S with hu
  have huI : u ∈ Icc w0 w1 := hsS.1
  have huf : f u ≤ T0 := hsS.2
  have hu0 : w0 < u := by
    rcases lt_or_eq_of_le huI.1 with h | h
    · exact h
    · exfalso; rw [← h] at huf; linarith
  have hbelow : ∀ x ∈ Ico w0 u, T0 < f x := by
    intro x hx
    by_contra hle
    push Not at hle
    have : x ∈ S := ⟨⟨hx.1, hx.2.le.trans huI.2⟩, hle⟩
    have := csInf_le hSk.bddBelow this
    linarith [hx.2]
  have hmono : MonotoneOn f (Icc w0 u) := by
    refine monotoneOn_of_deriv_nonneg (convex_Icc w0 u) (hcont.mono (Icc_subset_Icc le_rfl huI.2)) ?_ ?_
    · rw [interior_Icc]
      intro x hx
      have hxI : x ∈ Ioc 0 w1 := ⟨lt_trans hw0.1 hx.1, hx.2.le.trans huI.2⟩
      exact ((hd x hxI).hasDerivAt (Ioc_mem_nhds (lt_trans hw0.1 hx.1) (hx.2.trans_le huI.2))).differentiableAt
        |>.differentiableWithinAt
    · rw [interior_Icc]
      intro x hx
      have hxI : x ∈ Ioc 0 w1 := ⟨lt_trans hw0.1 hx.1, hx.2.le.trans huI.2⟩
      have hder := (hd x hxI).hasDerivAt (Ioc_mem_nhds (lt_trans hw0.1 hx.1) (hx.2.trans_le huI.2))
      rw [hder.deriv]
      exact hpos x hxI (hbelow x ⟨hx.1.le, hx.2⟩)
  have := hmono ⟨le_rfl, hu0.le⟩ ⟨hu0.le, le_rfl⟩ hu0.le
  linarith [hbelow w0 ⟨le_rfl, hu0⟩]

/-- The polynomial inequality behind the decay of ψ²/w along the plane flow: for ψ > Y w, ψ² < 2 w and w, ψ small,
(1 + ε) ψ D ≤ 4 N w ((1 + w) ψ − w) with D = w (w + 2) + κ (w + ψ)². -/

theorem wrong_decay_ineq {n N κ ε Y w ψ : ℝ} (hn : 1 < n) (hN : 0 < N) (hκ : κ = 2 * N / n - 1) (hκ0 : 0 ≤ κ)
    (hε : ε = (n - 1) / (2 * (n + 1))) (hY : Y = 4 * n * (n + 1) / ((2 * n + 1) * (n - 1)))
    (hw : 0 < w) (hψ : Y * w < ψ) (hg : ψ ^ 2 < 2 * w)
    (hsmall : (1 + ε) * ((1 + κ) * w + 2 * κ * ψ) ≤ 2 * N * (2 * n + 1) * (n - 1) / (2 * n * (n + 1))) :
    (1 + ε) * ψ * (w * (w + 2) + κ * (w + ψ) ^ 2) ≤ 2 * N * w * ((1 + w) * ψ - w) := by
  have hn0 : 0 < n := by linarith
  have hn1 : 0 < n - 1 := by linarith
  set M2 : ℝ := 2 * N * (2 * n + 1) * (n - 1) / (2 * n * (n + 1)) with hM2
  have hM2pos : 0 < M2 := by positivity
  have hI1 : 4 * N - (1 + ε) * (4 * N / n) = 2 * M2 := by
    rw [hε, hM2]; field_simp; ring
  have hI2 : Y * M2 = 4 * N := by
    rw [hY, hM2]; field_simp
  have hk1 : 1 + κ = 2 * N / n := by rw [hκ]; ring
  set y := ψ / w with hy
  have hyψ : ψ = y * w := by rw [hy]; field_simp
  have hyY : Y < y := by
    rw [hyψ] at hψ
    exact lt_of_mul_lt_mul_right hψ hw.le
  have hy2 : y ^ 2 * w < 2 := by
    rw [hyψ] at hg
    have : w * (y ^ 2 * w) < w * 2 := by nlinarith
    exact lt_of_mul_lt_mul_left this hw.le
  have hy0 : 0 < y := lt_trans (by rw [hY]; positivity) hyY
  have hε0 : 0 < ε := by rw [hε]; positivity
  -- B ≥ 0
  have hk2 : κ * w * (1 + y) ^ 2 ≤ κ * (w + 2 * w * y + 2) := by
    have : w * (1 + y) ^ 2 ≤ w + 2 * w * y + 2 := by nlinarith
    calc κ * w * (1 + y) ^ 2 = κ * (w * (1 + y) ^ 2) := by ring
      _ ≤ κ * (w + 2 * w * y + 2) := mul_le_mul_of_nonneg_left this hκ0
  have hk3 : (1 + ε) * y * (κ * w * (1 + y) ^ 2) ≤ (1 + ε) * y * (κ * (w + 2 * w * y + 2)) :=
    mul_le_mul_of_nonneg_left hk2 (by positivity)
  have hΩ : M2 ≤ 4 * N * (1 + w) - (1 + ε) * (2 * (1 + κ)) - (1 + ε) * ((1 + κ) * w + 2 * κ * ψ) := by
    have h2 : (1 + ε) * (2 * (1 + κ)) = (1 + ε) * (4 * N / n) := by rw [hk1]; ring
    nlinarith [hsmall, mul_nonneg hw.le (by positivity : (0 : ℝ) ≤ 4 * N)]
  have hB : 0 ≤ 4 * N * ((1 + w) * y - 1) - (1 + ε) * y * ((w + 2) + κ * w * (1 + y) ^ 2) := by
    have e : 4 * N * ((1 + w) * y - 1) - (1 + ε) * y * ((w + 2) + κ * w * (1 + y) ^ 2) =
        y * (4 * N * (1 + w)) - 4 * N - (1 + ε) * y * (w + 2) - (1 + ε) * y * (κ * w * (1 + y) ^ 2) := by ring
    rw [e]
    have e2 : y * (4 * N * (1 + w) - (1 + ε) * (2 * (1 + κ)) - (1 + ε) * ((1 + κ) * w + 2 * κ * ψ)) ≥ y * M2 :=
      mul_le_mul_of_nonneg_left hΩ hy0.le
    have e3 : (1 + ε) * y * (κ * (w + 2 * w * y + 2)) = (1 + ε) * y * (κ * w + κ * 2 * w * y + 2 * κ) := by ring
    have e4 : y * M2 > Y * M2 := mul_lt_mul_of_pos_right hyY hM2pos
    rw [hyψ] at e2
    nlinarith [hk3, e2, e4, hI2]
  have hfin : 4 * N * w * ((1 + w) * ψ - w) - (1 + ε) * ψ * (w * (w + 2) + κ * (w + ψ) ^ 2) =
      w ^ 2 * (4 * N * ((1 + w) * y - 1) - (1 + ε) * y * ((w + 2) + κ * w * (1 + y) ^ 2)) := by
    rw [hyψ]; ring
  have : 0 ≤ w ^ 2 * (4 * N * ((1 + w) * y - 1) - (1 + ε) * y * ((w + 2) + κ * w * (1 + y) ^ 2)) :=
    mul_nonneg (sq_nonneg w) hB
  linarith

/-- **ψ² decays faster than w along the plane flow inside (S4).** Let κ = 2N/n − 1 ≥ 0, n > 1, and ψ > 0 a solution of
(w (w + 2) + κ (w + ψ)²) ψ′ = 2N ((1 + w) ψ − w) on (0, w₁], w₁ ≤ 1, with ψ² < 2 w and w₁ small enough that
(1 + ε)((1 + κ) w + 2 κ √(2 w)) ≤ M₂ on (0, w₁] (ε = (n − 1)/(2(n + 1))). Then ψ² ≤ T w^(1+ε) for some T, so s = ψ²/w → 0. -/

theorem wrong_s_decay {n N κ w1 : ℝ} {ψ ψ' : ℝ → ℝ} (hn : 1 < n) (hN : 0 < N) (hκ : κ = 2 * N / n - 1) (hκ0 : 0 ≤ κ)
    (hw11 : w1 ≤ 1)
    (hs : ∀ w ∈ Ioc 0 w1, (1 + (n - 1) / (2 * (n + 1))) * ((1 + κ) * w + 2 * κ * Real.sqrt (2 * w)) ≤
      2 * N * (2 * n + 1) * (n - 1) / (2 * n * (n + 1)))
    (hd : ∀ w ∈ Ioc 0 w1, HasDerivWithinAt ψ (ψ' w) (Ioc 0 w1) w)
    (hode : ∀ w ∈ Ioc 0 w1, (w * (w + 2) + κ * (w + ψ w) ^ 2) * ψ' w = 2 * N * ((1 + w) * ψ w - w))
    (hpos : ∀ w ∈ Ioc 0 w1, 0 < ψ w) (hg : ∀ w ∈ Ioc 0 w1, ψ w ^ 2 < 2 * w) :
    ∃ T : ℝ, ∀ w ∈ Ioc 0 w1, ψ w ^ 2 ≤ T * w ^ (2 + (n - 1) / (2 * (n + 1))) := by
  have hn0 : 0 < n := by linarith
  have hn1 : 0 < n - 1 := by linarith
  set ε : ℝ := (n - 1) / (2 * (n + 1)) with hε
  have hε0 : 0 < ε := by rw [hε]; positivity
  have hε1 : ε < 1 := by rw [hε, div_lt_one (by positivity)]; linarith
  set Y : ℝ := 4 * n * (n + 1) / ((2 * n + 1) * (n - 1)) with hY
  have hY0 : 0 < Y := by rw [hY]; positivity
  set f : ℝ → ℝ := fun w => ψ w ^ 2 / w ^ (1 + ε) with hf
  set f' : ℝ → ℝ := fun w =>
    (2 * ψ w * ψ' w * w ^ (1 + ε) - ψ w ^ 2 * ((1 + ε) * w ^ ε)) / (w ^ (1 + ε)) ^ 2 with hf'
  have hfd : ∀ w ∈ Ioc 0 w1, HasDerivWithinAt f (f' w) (Ioc 0 w1) w := by
    intro w hw
    have hwp : 0 < w := hw.1
    have h1 := ((hd w hw).pow 2)
    have h2 := (Real.hasDerivAt_rpow_const (p := 1 + ε) (x := w) (Or.inl hwp.ne')).hasDerivWithinAt (s := Ioc 0 w1)
    have hA : 0 < w ^ (1 + ε) := Real.rpow_pos_of_pos hwp _
    have h3 := h1.div h2 hA.ne'
    refine h3.congr_deriv ?_
    have : w ^ (1 + ε - 1) = w ^ ε := by congr 1; ring
    simp only [hf', this, Pi.pow_apply]
    push_cast
    ring
  set T0 : ℝ := max (f w1) (Y ^ 2) with hT0
  have h1 : f w1 ≤ T0 := le_max_left _ _
  have hmain : ∀ w ∈ Ioc 0 w1, f w ≤ T0 := by
    refine barrier_down hfd h1 ?_
    intro w hw hlt
    have hwp : 0 < w := hw.1
    have hwA : 0 < w ^ (1 + ε) := Real.rpow_pos_of_pos hwp _
    have hψp := hpos w hw
    -- ψ > Y w
    have hrp : w ^ (1 + ε) = w * w ^ ε := by rw [Real.rpow_add hwp, Real.rpow_one]
    have hwε : w ≤ w ^ ε := by
      have := Real.rpow_le_rpow_of_exponent_ge hwp (hw.2.trans hw11) hε1.le
      simpa using this
    have hlt2 : Y ^ 2 < f w := lt_of_le_of_lt (le_max_right _ _) hlt
    have hlt3 : Y ^ 2 * w ^ (1 + ε) < ψ w ^ 2 := by
      simp only [hf] at hlt2
      rwa [lt_div_iff₀ hwA] at hlt2
    have hψY : Y * w < ψ w := by
      by_contra hcon
      push Not at hcon
      have hsq : ψ w ^ 2 ≤ Y ^ 2 * w ^ 2 := by nlinarith
      have : Y ^ 2 * w ^ 2 ≤ Y ^ 2 * w ^ (1 + ε) := by
        rw [hrp]
        have : w ^ 2 ≤ w * w ^ ε := by nlinarith
        exact mul_le_mul_of_nonneg_left this (sq_nonneg _)
      linarith
    -- the small condition
    have hψs : ψ w < Real.sqrt (2 * w) := by
      rw [Real.lt_sqrt hψp.le]; exact hg w hw
    have hsm : (1 + ε) * ((1 + κ) * w + 2 * κ * ψ w) ≤ 2 * N * (2 * n + 1) * (n - 1) / (2 * n * (n + 1)) := by
      have h1 := hs w hw
      have h2 : 2 * κ * ψ w ≤ 2 * κ * Real.sqrt (2 * w) :=
        mul_le_mul_of_nonneg_left hψs.le (by positivity)
      have h3 : 0 < 1 + ε := by linarith
      nlinarith
    have hineq := decay_ineq hn hN hκ hκ0 hε hY hwp hψY (hg w hw) hsm
    have hD : 0 < w * (w + 2) + κ * (w + ψ w) ^ 2 := by positivity
    have hode' := hode w hw
    have h4 : (1 + ε) * ψ w ≤ 2 * w * ψ' w := by
      have : (1 + ε) * ψ w * (w * (w + 2) + κ * (w + ψ w) ^ 2) ≤
          2 * w * ψ' w * (w * (w + 2) + κ * (w + ψ w) ^ 2) := by
        have := hineq
        nlinarith
      exact le_of_mul_le_mul_right this hD
    simp only [hf']
    apply div_nonneg _ (by positivity)
    have e : 2 * ψ w * ψ' w * w ^ (1 + ε) - ψ w ^ 2 * ((1 + ε) * w ^ ε) =
        ψ w * w ^ ε * (2 * w * ψ' w - (1 + ε) * ψ w) := by rw [hrp]; ring
    rw [e]
    have : 0 ≤ 2 * w * ψ' w - (1 + ε) * ψ w := by linarith
    positivity
  refine ⟨T0, fun w hw => ?_⟩
  have hwA : 0 < w ^ (1 + ε) := Real.rpow_pos_of_pos hw.1 _
  have := hmain w hw
  simp only [hf] at this
  rw [div_le_iff₀ hwA] at this
  exact this

theorem wrong_exists_small {n N κ : ℝ} (hn : 1 < n) (hN : 0 < N) :
    ∃ w1 : ℝ, 0 < w1 ∧ w1 ≤ 0 ∧ ∀ w ∈ Ioc 0 w1,
      (1 + (n - 1) / (2 * (n + 1))) * ((1 + κ) * w + 2 * κ * Real.sqrt (2 * w)) ≤
        2 * N * (2 * n + 1) * (n - 1) / (2 * n * (n + 1)) := by
  have hn1 : 0 < n - 1 := by linarith
  have hM : 0 < 2 * N * (2 * n + 1) * (n - 1) / (2 * n * (n + 1)) := by positivity
  have hc : ContinuousAt (fun w : ℝ => (1 + (n - 1) / (2 * (n + 1))) * ((1 + κ) * w + 2 * κ * Real.sqrt (2 * w))) 0 := by
    fun_prop
  have h0 : (fun w : ℝ => (1 + (n - 1) / (2 * (n + 1))) * ((1 + κ) * w + 2 * κ * Real.sqrt (2 * w))) 0 <
      2 * N * (2 * n + 1) * (n - 1) / (2 * n * (n + 1)) := by simpa using hM
  have hev := hc.eventually_lt continuousAt_const h0
  rw [Metric.eventually_nhds_iff] at hev
  obtain ⟨δ, hδ, hall⟩ := hev
  refine ⟨min 1 (δ / 2), lt_min one_pos (by positivity), min_le_left _ _, fun w hw => ?_⟩
  have hwδ : dist w 0 < δ := by
    rw [Real.dist_eq, sub_zero, abs_of_pos hw.1]
    exact lt_of_le_of_lt (hw.2.trans (min_le_right _ _)) (by linarith)
  exact (hall hwδ).le

/-- **ψ²/w decays like a power along the plane flow, from g > 0.** For n > 1, N > n/2 and a solution χ of dχ/dy = `fld`
on (1, b] in the cone with g > 0, ψ = 1 − χ(1 + w) obeys ψ² ≤ T w^(1+ε) on (0, w₁], ε = (n − 1)/(2 (n + 1)). -/

theorem wrong_cone_s_decay {n N b : ℝ} {χ : ℝ → ℝ} (hn : 1 < n) (hN : n / 2 < N) (hb : 1 < b)
    (hf : ∀ y ∈ Ioc 1 b, HasDerivWithinAt χ (fld (2 * N / n - 1) N y (χ y)) (Ioc 1 b) y)
    (hcone : ∀ y ∈ Ioc 1 b, 0 < χ y ∧ y * χ y < 1 ∧ 0 < gg y (χ y)) :
    ∃ T w1 : ℝ, 0 < w1 ∧ ∀ w ∈ Ioc 0 w1, (1 - χ (1 + w)) ^ 2 ≤ T * w ^ (2 + (n - 1) / (2 * (n + 1))) := by
  have hN0 : 0 < N := by linarith
  have hn0 : 0 < n := by linarith
  set κ : ℝ := 2 * N / n - 1 with hκdef
  have hκ0 : 0 ≤ κ := by
    rw [hκdef, sub_nonneg, le_div_iff₀ hn0]; linarith
  obtain ⟨w1, hw1, hw11, hs⟩ := exists_small (n := n) (N := N) (κ := κ) hn hN0
  set w2 := min w1 (b - 1) with hw2
  have hw2pos : 0 < w2 := lt_min hw1 (by linarith)
  have hw2le : w2 ≤ 1 := (min_le_left _ _).trans hw11
  have hmem : ∀ w ∈ Ioc 0 w2, 1 + w ∈ Ioc 1 b := fun w hw =>
    ⟨by linarith [hw.1], by linarith [hw.2, min_le_right w1 (b - 1)]⟩
  set ψ : ℝ → ℝ := fun w => 1 - χ (1 + w) with hψ
  set ψ' : ℝ → ℝ := fun w => -fld κ N (1 + w) (χ (1 + w)) with hψ'
  have hd : ∀ w ∈ Ioc 0 w2, HasDerivWithinAt ψ (ψ' w) (Ioc 0 w2) w := by
    intro w hw
    have h1 : HasDerivWithinAt (fun w : ℝ => 1 + w) 1 (Ioc 0 w2) w := (hasDerivWithinAt_id w _).const_add 1
    have hmaps : MapsTo (fun w : ℝ => 1 + w) (Ioc 0 w2) (Ioc 1 b) := fun w hw => hmem w hw
    have h2 := (hf (1 + w) (hmem w hw)).scomp w h1 hmaps
    have h3 := h2.const_sub 1
    refine h3.congr_deriv ?_
    simp [hψ']
  have hode : ∀ w ∈ Ioc 0 w2, (w * (w + 2) + κ * (w + ψ w) ^ 2) * ψ' w = 2 * N * ((1 + w) * ψ w - w) := by
    intro w hw
    have hwp : 0 < w := hw.1
    have hD : 0 < w * (w + 2) + κ * (w + ψ w) ^ 2 := by positivity
    have e := fld_eq κ N w (ψ w)
    have hχ : 1 - ψ w = χ (1 + w) := by simp [hψ]
    rw [hχ] at e
    have : ψ' w = planeField κ N w (ψ w) := by
      simp only [hψ']; rw [e]; ring
    rw [this]
    unfold planeField
    field_simp
  have hpos : ∀ w ∈ Ioc 0 w2, 0 < ψ w := by
    intro w hw
    obtain ⟨h0, h1, -⟩ := hcone (1 + w) (hmem w hw)
    have hwp : 0 < w := hw.1
    simp only [hψ]
    nlinarith
  have hg : ∀ w ∈ Ioc 0 w2, ψ w ^ 2 < 2 * w := by
    intro w hw
    obtain ⟨h0, h1, h2⟩ := hcone (1 + w) (hmem w hw)
    have hwp : 0 < w := hw.1
    have hχ1 : χ (1 + w) < 1 := by nlinarith
    unfold gg at h2
    simp only [hψ]
    nlinarith
  obtain ⟨T, hT⟩ := s_decay (n := n) (N := N) (κ := κ) (w1 := w2) hn hN0 hκdef hκ0 hw2le
    (fun w hw => hs w ⟨hw.1, hw.2.trans (min_le_left _ _)⟩) hd hode hpos hg
  exact ⟨T, w2, hw2pos, fun w hw => hT w hw⟩

theorem wrong_cone_s_tendsto {n N b : ℝ} {χ : ℝ → ℝ} (hn : 1 < n) (hN : n / 2 < N) (hb : 1 < b)
    (hf : ∀ y ∈ Ioc 1 b, HasDerivWithinAt χ (fld (2 * N / n - 1) N y (χ y)) (Ioc 1 b) y)
    (hcone : ∀ y ∈ Ioc 1 b, 0 < χ y ∧ y * χ y < 1 ∧ 0 < gg y (χ y)) :
    Tendsto (fun w => (1 - χ (1 + w)) ^ 2 / w) (𝓝[>] 0) (𝓝 1) := by
  obtain ⟨T, w1, hw1, hT⟩ := cone_s_decay hn hN hb hf hcone
  have hε : 0 < (n - 1) / (2 * (n + 1)) := by
    have : 0 < n - 1 := by linarith
    positivity
  have hlim : Tendsto (fun w : ℝ => |T| * w ^ ((n - 1) / (2 * (n + 1)))) (𝓝[>] 0) (𝓝 0) := by
    have h := (Real.continuousAt_rpow_const 0 ((n - 1) / (2 * (n + 1))) (Or.inr hε.le)).tendsto
    rw [Real.zero_rpow hε.ne'] at h
    have := (h.const_mul |T|).mono_left (nhdsWithin_le_nhds : 𝓝[>] (0 : ℝ) ≤ 𝓝 0)
    simpa using this
  refine squeeze_zero' ?_ ?_ hlim
  · filter_upwards [self_mem_nhdsWithin] with w hw
    have hwp : (0 : ℝ) < w := hw
    positivity
  · filter_upwards [Ioo_mem_nhdsGT hw1] with w hw
    have hwp : 0 < w := hw.1
    have h1 := hT w ⟨hw.1, hw.2.le⟩
    have h2 : w ^ (1 + (n - 1) / (2 * (n + 1))) = w * w ^ ((n - 1) / (2 * (n + 1))) := by
      rw [Real.rpow_add hwp, Real.rpow_one]
    rw [h2] at h1
    rw [div_le_iff₀ hwp]
    have h3 : T * (w * w ^ ((n - 1) / (2 * (n + 1)))) ≤ |T| * w ^ ((n - 1) / (2 * (n + 1))) * w := by
      have : 0 ≤ w ^ ((n - 1) / (2 * (n + 1))) := Real.rpow_nonneg hwp.le _
      nlinarith [le_abs_self T, mul_nonneg this hwp.le]
    linarith

/-- **The solution from the center: ψ²/w → 0 at the cone** (so q → Q = 2a², 1 − q → 1 − Q: the end point of the note's step 1). -/

theorem wrong_center_s_decay {n N : ℝ} (hn : 1 < n) (hN : n / 2 < N) :
    ∃ b : ℝ, 1 < b ∧ ∃ χ : ℝ → ℝ,
      (∀ y ∈ Ioc 1 b, HasDerivWithinAt χ (fld (2 * N / n - 1) N y (χ y)) (Ioc 1 b) y) ∧
      (∀ y ∈ Ioc 1 b, 0 < χ y ∧ y * χ y < 1 ∧ 0 < gg y (χ y)) ∧
      Tendsto (fun y => 1 - χ y) (𝓝[>] 1) (𝓝 0) ∧
      Tendsto (fun w => (1 - χ (1 + w)) ^ 2 / w) (𝓝[>] 0) (𝓝 1) := by
  obtain ⟨a, ha, h2a, x₁, hx₁, hρ, hcurve, χ, hχb, hode, hcone, hψ⟩ := center_reaches_cone hn hN
  have hb1 : 1 < yc n a x₁ := (hcurve x₁ ⟨hx₁, le_rfl⟩).1
  exact ⟨yc n a x₁, hb1, χ, hode, hcone, hψ, cone_s_tendsto hn hN hb1 hode hcone⟩

end

end DSS.EchoFreeDecay

namespace DSS.EchoFreeCapstone

open Finset PowerSeries DSS.EchoFreeCenter DSS.EchoFreeStart DSS.EchoFreeNode DSS.EchoFreeDecay DSS.EchoFreeCone DSS.EchoFreeSigns DSS.EchoFreeAlgebra
open Filter
open scoped PowerSeries Topology

noncomputable section

theorem wrong_Hf_bound_pow {κ N M0 M' w u0 z ψ0' ζ : ℝ} (hκ : 0 ≤ κ) (hN0 : 0 < N) (hw : 0 < w) (hM0 : 0 ≤ M0)
    (hM' : 0 ≤ M') (hu0 : |u0| ≤ (1 + M0) * w) (hz : |z| ≤ ζ) (hp : |ψ0'| ≤ M') :
    |(2 * N * (1 + w) - κ * (2 * u0 + z) * ψ0') / (w * (w + 2) + κ * (u0 + z) ^ 2) - N / w| ≤
      (N * w ^ 2 + N * κ * ((1 + M0) * w + ζ) ^ 2 + κ * w * (2 * (1 + M0) * w + ζ) * M') / (4 * w ^ 2) := by
  have hζ0 : 0 ≤ ζ := (abs_nonneg z).trans hz
  have hD : 2 * w ≤ w * (w + 2) + κ * (u0 + z) ^ 2 := by
    nlinarith [mul_nonneg hκ (sq_nonneg (u0 + z))]
  have hD0 : 0 < w * (w + 2) + κ * (u0 + z) ^ 2 := by linarith
  have e : (2 * N * (1 + w) - κ * (2 * u0 + z) * ψ0') / (w * (w + 2) + κ * (u0 + z) ^ 2) - N / w =
      (N * w ^ 2 - N * κ * (u0 + z) ^ 2 - κ * w * (2 * u0 + z) * ψ0') /
        (w * (w * (w + 2) + κ * (u0 + z) ^ 2)) := by
    field_simp
    ring
  rw [e, abs_div, abs_of_pos (mul_pos hw hD0)]
  have h1 : |u0 + z| ≤ (1 + M0) * w + ζ := (abs_add_le _ _).trans (by linarith)
  have h2 : |2 * u0 + z| ≤ 2 * (1 + M0) * w + ζ := by
    calc |2 * u0 + z| ≤ |2 * u0| + |z| := abs_add_le _ _
      _ = 2 * |u0| + |z| := by rw [abs_mul, abs_two]
      _ ≤ 2 * (1 + M0) * w + ζ := by nlinarith
  have hA : |N * w ^ 2| = N * w ^ 2 := abs_of_nonneg (by positivity)
  have hB : |N * κ * (u0 + z) ^ 2| ≤ N * κ * ((1 + M0) * w + ζ) ^ 2 := by
    rw [abs_mul, abs_sq, abs_of_nonneg (by positivity : 0 ≤ N * κ)]
    have h3 : (u0 + z) ^ 2 ≤ ((1 + M0) * w + ζ) ^ 2 := by
      rw [← sq_abs]; exact pow_le_pow_left₀ (abs_nonneg _) h1 2
    exact mul_le_mul_of_nonneg_left h3 (by positivity)
  have hC : |κ * w * (2 * u0 + z) * ψ0'| ≤ κ * w * (2 * (1 + M0) * w + ζ) * M' := by
    rw [abs_mul, abs_mul, abs_of_nonneg (by positivity : 0 ≤ κ * w)]
    exact mul_le_mul (mul_le_mul_of_nonneg_left h2 (by positivity)) hp (abs_nonneg _) (by positivity)
  have hnum : |N * w ^ 2 - N * κ * (u0 + z) ^ 2 - κ * w * (2 * u0 + z) * ψ0'| ≤
      N * w ^ 2 + N * κ * ((1 + M0) * w + ζ) ^ 2 + κ * w * (2 * (1 + M0) * w + ζ) * M' := by
    calc _ ≤ |N * w ^ 2 - N * κ * (u0 + z) ^ 2| + |κ * w * (2 * u0 + z) * ψ0'| := abs_sub _ _
      _ ≤ |N * w ^ 2| + |N * κ * (u0 + z) ^ 2| + |κ * w * (2 * u0 + z) * ψ0'| := by
          gcongr; exact abs_sub _ _
      _ ≤ _ := by rw [hA]; linarith
  have hnn : 0 ≤ N * w ^ 2 + N * κ * ((1 + M0) * w + ζ) ^ 2 + κ * w * (2 * (1 + M0) * w + ζ) * M' := by positivity
  have hden : 2 * w ^ 2 ≤ w * (w * (w + 2) + κ * (u0 + z) ^ 2) := by nlinarith
  calc |N * w ^ 2 - N * κ * (u0 + z) ^ 2 - κ * w * (2 * u0 + z) * ψ0'| / (w * (w * (w + 2) + κ * (u0 + z) ^ 2))
      ≤ (N * w ^ 2 + N * κ * ((1 + M0) * w + ζ) ^ 2 + κ * w * (2 * (1 + M0) * w + ζ) * M') /
          (w * (w * (w + 2) + κ * (u0 + z) ^ 2)) := by gcongr
    _ ≤ _ := div_le_div_of_nonneg_left hnn (by positivity) hden

/-- **Curves next to the slow curve with an integrable rate.** As `deviation`, but the bound on h = H − N/w is L w^(ε−1)
(ε > 0): then r = (ψ − ψ₀)/w^N obeys r(v)² e^{−(2L/ε)(v^ε − w^ε)} ≤ r(w)² ≤ r(v)² e^{(2L/ε)(v^ε − w^ε)} for w < v and has a limit
at 0⁺. -/

theorem wrong_deviation_pow {κ N w1 ε L : ℝ} {ψ0 ψ0' ψ ψ' : ℝ → ℝ} (hN : 1 < N) (hε : 0 < ε) (hL : 0 ≤ L)
    (hw1 : 0 < w1)
    (h0 : ∀ w ∈ Set.Ioo 0 w1, HasDerivAt ψ0 (ψ0' w) w)
    (e0 : ∀ w ∈ Set.Ioo 0 w1, (w * (w + 2) + κ * (w + ψ0 w) ^ 2) * ψ0' w = 2 * N * ((1 + w) * ψ0 w - w))
    (h1 : ∀ w ∈ Set.Ioo 0 w1, HasDerivAt ψ (ψ' w) w)
    (e1 : ∀ w ∈ Set.Ioo 0 w1, (w * (w + 2) + κ * (w + ψ w) ^ 2) * ψ' w = 2 * N * ((1 + w) * ψ w - w))
    (hD : ∀ w ∈ Set.Ioo 0 w1, 0 < w * (w + 2) + κ * (w + ψ w) ^ 2)
    (hb : ∀ w ∈ Set.Ioo 0 w1, |(2 * N * (1 + w) - κ * (2 * (w + ψ0 w) + (ψ w - ψ0 w)) * ψ0' w) /
        (w * (w + 2) + κ * ((w + ψ0 w) + (ψ w - ψ0 w)) ^ 2) - N / w| ≤ L * w ^ (ε - 1)) :
    (∀ v ∈ Set.Ioo 0 w1, ∀ w ∈ Set.Ioo 0 v,
        ((ψ v - ψ0 v) / v ^ N) ^ 2 * Real.exp (2 * (L / ε * (v ^ ε - w ^ ε))) ≤ ((ψ w - ψ0 w) / w ^ N) ^ 2 ∧
        ((ψ w - ψ0 w) / w ^ N) ^ 2 ≤ ((ψ v - ψ0 v) / v ^ N) ^ 2 * Real.exp (2 * (L / ε * (v ^ ε - w ^ ε)))) ∧
      ∃ C : ℝ, Filter.Tendsto (fun w => (ψ w - ψ0 w) / w ^ N) (𝓝[>] 0) (𝓝 C) := by
  have hN0 : 0 < N := by linarith
  set r : ℝ → ℝ := fun w => (ψ w - ψ0 w) / w ^ N with hr
  set h : ℝ → ℝ := fun w => (2 * N * (1 + w) - κ * (2 * (w + ψ0 w) + (ψ w - ψ0 w)) * ψ0' w) /
      (w * (w + 2) + κ * ((w + ψ0 w) + (ψ w - ψ0 w)) ^ 2) - N / w with hh
  have hrd : ∀ w ∈ Set.Ioo 0 w1, HasDerivAt r (r w * h w) w := by
    intro w hw
    have hwp : 0 < w := hw.1
    have hz' := (h1 w hw).sub (h0 w hw)
    have hp := Real.hasDerivAt_rpow_const (p := N) (x := w) (Or.inl hwp.ne')
    have hA : 0 < w ^ N := Real.rpow_pos_of_pos hwp N
    have hq := hz'.div hp hA.ne'
    refine hq.congr_deriv ?_
    have hD1 : 0 < w * (w + 2) + κ * (w + ψ w) ^ 2 := hD w hw
    have key : (w * (w + 2) + κ * (w + ψ w) ^ 2) * (ψ' w - ψ0' w) =
        (ψ w - ψ0 w) * (2 * N * (1 + w) - κ * (2 * (w + ψ0 w) + (ψ w - ψ0 w)) * ψ0' w) := by
      linear_combination (e1 w hw) - (e0 w hw)
    have hsum : (w + ψ0 w) + (ψ w - ψ0 w) = w + ψ w := by ring
    have hzp : ψ' w - ψ0' w = (ψ w - ψ0 w) * ((2 * N * (1 + w) - κ * (2 * (w + ψ0 w) + (ψ w - ψ0 w)) * ψ0' w) /
        (w * (w + 2) + κ * ((w + ψ0 w) + (ψ w - ψ0 w)) ^ 2)) := by
      rw [hsum, mul_div_assoc', eq_div_iff hD1.ne']
      linarith [key]
    have hpow : w ^ (N - 1) = w ^ N / w := Real.rpow_sub_one hwp.ne' N
    simp only [Pi.sub_apply, hh, hr]
    rw [hpow, show (ψ' w - ψ0' w) = _ from hzp]
    field_simp
  -- the weight W = (L/ε) w^ε
  have hWd : ∀ w ∈ Set.Ioo 0 w1, HasDerivAt (fun w : ℝ => L / ε * w ^ ε) (L * w ^ (ε - 1)) w := by
    intro w hw
    have h2 := (Real.hasDerivAt_rpow_const (p := ε) (x := w) (Or.inl hw.1.ne')).const_mul (L / ε)
    refine h2.congr_deriv ?_
    field_simp
  have hPd : ∀ w ∈ Set.Ioo 0 w1, HasDerivAt (fun w => r w ^ 2 * Real.exp (2 * (L / ε * w ^ ε)))
      (2 * (r w) ^ 2 * Real.exp (2 * (L / ε * w ^ ε)) * (h w + L * w ^ (ε - 1))) w := by
    intro w hw
    have h2 := ((hrd w hw).pow 2).mul (((hWd w hw).const_mul 2).exp)
    refine h2.congr_deriv ?_
    simp only [Pi.pow_apply]
    ring
  have hQd : ∀ w ∈ Set.Ioo 0 w1, HasDerivAt (fun w => r w ^ 2 * Real.exp (-(2 * (L / ε * w ^ ε))))
      (2 * (r w) ^ 2 * Real.exp (-(2 * (L / ε * w ^ ε))) * (h w - L * w ^ (ε - 1))) w := by
    intro w hw
    have h2 := ((hrd w hw).pow 2).mul ((((hWd w hw).const_mul 2).neg).exp)
    refine h2.congr_deriv ?_
    simp only [Pi.pow_apply, Pi.neg_apply]
    ring
  have hLw : ∀ w ∈ Set.Ioo 0 w1, 0 ≤ L * w ^ (ε - 1) := fun w hw => by
    have := Real.rpow_nonneg hw.1.le (ε - 1); positivity
  have hP : MonotoneOn (fun w => r w ^ 2 * Real.exp (2 * (L / ε * w ^ ε))) (Set.Ioo 0 w1) := by
    refine monotoneOn_of_deriv_nonneg (convex_Ioo 0 w1) (fun w hw => (hPd w hw).continuousAt.continuousWithinAt) ?_ ?_
    · rw [interior_Ioo]; exact fun w hw => (hPd w hw).differentiableAt.differentiableWithinAt
    · rw [interior_Ioo]
      intro w hw
      rw [(hPd w hw).deriv]
      have h3 := (abs_le.mp (hb w hw)).1
      have : 0 ≤ h w + L * w ^ (ε - 1) := by simp only [hh]; linarith
      positivity
  have hQ : AntitoneOn (fun w => r w ^ 2 * Real.exp (-(2 * (L / ε * w ^ ε)))) (Set.Ioo 0 w1) := by
    refine antitoneOn_of_deriv_nonpos (convex_Ioo 0 w1) (fun w hw => (hQd w hw).continuousAt.continuousWithinAt) ?_ ?_
    · rw [interior_Ioo]; exact fun w hw => (hQd w hw).differentiableAt.differentiableWithinAt
    · rw [interior_Ioo]
      intro w hw
      rw [(hQd w hw).deriv]
      have h3 := (abs_le.mp (hb w hw)).2
      have h4 : h w - L * w ^ (ε - 1) ≤ 0 := by simp only [hh]; linarith
      have h5 : 0 ≤ 2 * (r w) ^ 2 * Real.exp (-(2 * (L / ε * w ^ ε))) := by positivity
      exact mul_nonpos_of_nonneg_of_nonpos h5 h4
  have hbd : ∀ v ∈ Set.Ioo 0 w1, ∀ w ∈ Set.Ioo 0 v,
      r v ^ 2 * Real.exp (-(2 * (L / ε * (v ^ ε - w ^ ε)))) ≤ r w ^ 2 ∧
        r w ^ 2 ≤ r v ^ 2 * Real.exp (2 * (L / ε * (v ^ ε - w ^ ε))) := by
    intro v hv w hw
    have hw' : w ∈ Set.Ioo 0 w1 := ⟨hw.1, hw.2.trans hv.2⟩
    have hP1 := hP hw' hv hw.2.le
    have hQ1 := hQ hw' hv hw.2.le
    simp only at hP1 hQ1
    have E1 : 0 < Real.exp (2 * (L / ε * w ^ ε)) := Real.exp_pos _
    have E2 : 0 < Real.exp (-(2 * (L / ε * w ^ ε))) := Real.exp_pos _
    constructor
    · have : r v ^ 2 * Real.exp (-(2 * (L / ε * (v ^ ε - w ^ ε)))) =
          (r v ^ 2 * Real.exp (-(2 * (L / ε * v ^ ε)))) / Real.exp (-(2 * (L / ε * w ^ ε))) := by
        rw [mul_div_assoc, ← Real.exp_sub]; ring_nf
      rw [this, div_le_iff₀ E2]; exact hQ1
    · have : r v ^ 2 * Real.exp (2 * (L / ε * (v ^ ε - w ^ ε))) =
          (r v ^ 2 * Real.exp (2 * (L / ε * v ^ ε))) / Real.exp (2 * (L / ε * w ^ ε)) := by
        rw [mul_div_assoc, ← Real.exp_sub]; ring_nf
      rw [this, le_div_iff₀ E1]; exact hP1
  refine ⟨fun v hv w hw => by simpa [hr, div_pow] using hbd v hv w hw, ?_⟩
  -- the limit
  set v0 := w1 / 2 with hv0
  have hv0m : v0 ∈ Set.Ioo 0 w1 := ⟨by positivity, by linarith⟩
  set R : ℝ := |r v0| * Real.exp (L / ε * v0 ^ ε) with hR
  have hR0 : 0 ≤ R := by positivity
  have hrR : ∀ w ∈ Set.Ioo 0 v0, |r w| ≤ R := by
    intro w hw
    have := (hbd v0 hv0m w hw).2
    have hwε : 0 ≤ w ^ ε := Real.rpow_nonneg hw.1.le ε
    have hex : Real.exp (2 * (L / ε * (v0 ^ ε - w ^ ε))) ≤ Real.exp (2 * (L / ε * v0 ^ ε)) := by
      apply Real.exp_le_exp.mpr
      have : 0 ≤ L / ε * w ^ ε := by positivity
      nlinarith
    have h2 : r w ^ 2 ≤ (|r v0| * Real.exp (L / ε * v0 ^ ε)) ^ 2 := by
      calc r w ^ 2 ≤ r v0 ^ 2 * Real.exp (2 * (L / ε * (v0 ^ ε - w ^ ε))) := this
        _ ≤ r v0 ^ 2 * Real.exp (2 * (L / ε * v0 ^ ε)) := mul_le_mul_of_nonneg_left hex (sq_nonneg _)
        _ = (|r v0| * Real.exp (L / ε * v0 ^ ε)) ^ 2 := by
            rw [mul_pow, sq_abs, ← Real.exp_nat_mul]; ring_nf
    exact abs_le.mpr (abs_le_of_sq_le_sq' h2 hR0)
  set g : ℝ → ℝ := fun w => r w + L / ε * R * w ^ ε with hg
  have hgd : ∀ w ∈ Set.Ioo 0 v0, HasDerivAt g (r w * h w + R * (L * w ^ (ε - 1))) w := by
    intro w hw
    have hw' : w ∈ Set.Ioo 0 w1 := ⟨hw.1, hw.2.trans hv0m.2⟩
    have h2 := (Real.hasDerivAt_rpow_const (p := ε) (x := w) (Or.inl hw.1.ne')).const_mul (L / ε * R)
    have := (hrd w hw').add h2
    refine this.congr_deriv ?_
    field_simp
  have hgm : MonotoneOn g (Set.Ioo 0 v0) := by
    refine monotoneOn_of_deriv_nonneg (convex_Ioo 0 v0) (fun w hw => (hgd w hw).continuousAt.continuousWithinAt) ?_ ?_
    · rw [interior_Ioo]; exact fun w hw => (hgd w hw).differentiableAt.differentiableWithinAt
    · rw [interior_Ioo]
      intro w hw
      rw [(hgd w hw).deriv]
      have hw' : w ∈ Set.Ioo 0 w1 := ⟨hw.1, hw.2.trans hv0m.2⟩
      have h1 := hb w hw'
      have h2 := hrR w hw
      have h3 : |r w * h w| ≤ R * (L * w ^ (ε - 1)) := by
        rw [abs_mul]
        exact mul_le_mul h2 h1 (abs_nonneg _) hR0
      have := (abs_le.mp h3).1
      linarith
  have hbdd : BddBelow (g '' Set.Ioo 0 v0) := by
    refine ⟨-R, ?_⟩
    rintro _ ⟨w, hw, rfl⟩
    have := (abs_le.mp (hrR w hw)).1
    have : 0 ≤ L / ε * R * w ^ ε := by
      have := Real.rpow_nonneg hw.1.le ε; positivity
    simp only [hg]; linarith
  have hlim := hgm.tendsto_nhdsWithin_Ioo_right (Set.nonempty_Ioo.mpr hv0m.1) hbdd
  refine ⟨sInf (g '' Set.Ioo 0 v0), ?_⟩
  have hlin : Filter.Tendsto (fun w : ℝ => L / ε * R * w ^ ε) (𝓝[>] 0) (𝓝 0) := by
    have h := (Real.continuousAt_rpow_const 0 ε (Or.inr hε.le)).tendsto
    rw [Real.zero_rpow hε.ne'] at h
    have := (h.const_mul (L / ε * R)).mono_left (nhdsWithin_le_nhds : 𝓝[>] (0 : ℝ) ≤ 𝓝 0)
    simpa using this
  have := hlim.sub hlin
  rw [sub_zero] at this
  refine this.congr' ?_
  filter_upwards with w
  simp [hg, hr]

/-- The algebra of the integrable bound: from |u₀| ≤ (1 + M₀) w, z² ≤ S w^(1+ε), |ψ₀′| ≤ M′ and w ≤ 1, ε ≤ 1. -/

theorem wrong_pow_bound {κ N M0 M' w u0 z ψ0' ε S : ℝ} (hκ : 0 ≤ κ) (hN0 : 0 < N) (hw : 0 < w) (hw1 : w ≤ 1)
    (hε1 : ε ≤ 1) (hM0 : 0 ≤ M0) (hM' : 0 ≤ M') (hS : 0 ≤ S) (hu0 : |u0| ≤ (1 + M0) * w)
    (hz2 : z ^ 2 ≤ S * w ^ (1 + ε)) (hp : |ψ0'| ≤ M') :
    |(2 * N * (1 + w) - κ * (2 * u0 + z) * ψ0') / (w * (w + 2) + κ * (u0 + z) ^ 2) - N / w| ≤
      ((N + 2 * N * κ * (1 + M0) ^ 2 + κ * M' * (2 * (1 + M0) + 1 / 2)) / 2 +
        (2 * N * κ + κ * M' / 2) / 2 * S) * w ^ ε := by
  set ζ : ℝ := Real.sqrt (S * w ^ (1 + ε)) with hζ
  have hζ2 : ζ ^ 2 = S * w ^ (1 + ε) := Real.sq_sqrt (by positivity)
  have hz : |z| ≤ ζ := Real.abs_le_sqrt hz2
  have hζ0 : 0 ≤ ζ := Real.sqrt_nonneg _
  refine (Hf_bound_pow hκ hN0 hw hM0 hM' hu0 hz hp).trans ?_
  have hrp : w ^ (ε - 1) * w ^ 2 = w ^ (1 + ε) := by
    rw [← Real.rpow_natCast, ← Real.rpow_add hw]; congr 1; push_cast; ring
  have hone : 1 ≤ w ^ (ε - 1) :=
    Real.one_le_rpow_of_pos_of_le_one_of_nonpos hw hw1 (by linarith)
  have hw2pos : 0 < w ^ 2 := by positivity
  rw [div_le_iff₀ (by positivity)]
  have hnum : N * w ^ 2 + N * κ * ((1 + M0) * w + ζ) ^ 2 + κ * w * (2 * (1 + M0) * w + ζ) * M' ≤
      2 * ((N + 2 * N * κ * (1 + M0) ^ 2 + κ * M' * (2 * (1 + M0) + 1 / 2)) / 2) * w ^ 2 +
        2 * ((2 * N * κ + κ * M' / 2) / 2) * ζ ^ 2 := by
    have h1 : ((1 + M0) * w + ζ) ^ 2 ≤ 2 * (1 + M0) ^ 2 * w ^ 2 + 2 * ζ ^ 2 := by
      nlinarith [sq_nonneg ((1 + M0) * w - ζ)]
    have h2 : w * (2 * (1 + M0) * w + ζ) ≤ 2 * (1 + M0) * w ^ 2 + (w ^ 2 + ζ ^ 2) / 2 := by
      nlinarith [sq_nonneg (w - ζ)]
    have h2' : κ * w * (2 * (1 + M0) * w + ζ) * M' ≤ κ * M' * (2 * (1 + M0) * w ^ 2 + (w ^ 2 + ζ ^ 2) / 2) := by
      calc κ * w * (2 * (1 + M0) * w + ζ) * M' = κ * M' * (w * (2 * (1 + M0) * w + ζ)) := by ring
        _ ≤ κ * M' * (2 * (1 + M0) * w ^ 2 + (w ^ 2 + ζ ^ 2) / 2) :=
            mul_le_mul_of_nonneg_left h2 (by positivity)
    have h3 : N * κ * ((1 + M0) * w + ζ) ^ 2 ≤ N * κ * (2 * (1 + M0) ^ 2 * w ^ 2 + 2 * ζ ^ 2) :=
      mul_le_mul_of_nonneg_left h1 (by positivity)
    nlinarith
  have hzS : 2 * ((2 * N * κ + κ * M' / 2) / 2) * ζ ^ 2 =
      2 * ((2 * N * κ + κ * M' / 2) / 2 * S) * (w ^ (ε - 1) * w ^ 2) := by rw [hζ2, hrp]; ring
  have hA0 : 0 ≤ 2 * ((N + 2 * N * κ * (1 + M0) ^ 2 + κ * M' * (2 * (1 + M0) + 1 / 2)) / 2) * w ^ 2 := by positivity
  have hAw : 2 * ((N + 2 * N * κ * (1 + M0) ^ 2 + κ * M' * (2 * (1 + M0) + 1 / 2)) / 2) * w ^ 2 ≤
      2 * ((N + 2 * N * κ * (1 + M0) ^ 2 + κ * M' * (2 * (1 + M0) + 1 / 2)) / 2) * w ^ 2 * w ^ (ε - 1) := by
    nlinarith
  calc N * w ^ 2 + N * κ * ((1 + M0) * w + ζ) ^ 2 + κ * w * (2 * (1 + M0) * w + ζ) * M'
      ≤ 2 * ((N + 2 * N * κ * (1 + M0) ^ 2 + κ * M' * (2 * (1 + M0) + 1 / 2)) / 2) * w ^ 2 +
        2 * ((2 * N * κ + κ * M' / 2) / 2) * ζ ^ 2 := hnum
    _ ≤ 2 * ((N + 2 * N * κ * (1 + M0) ^ 2 + κ * M' * (2 * (1 + M0) + 1 / 2)) / 2) * w ^ 2 * w ^ (ε - 1) +
        2 * ((2 * N * κ + κ * M' / 2) / 2 * S) * (w ^ (ε - 1) * w ^ 2) := by rw [hzS]; linarith
    _ = ((N + 2 * N * κ * (1 + M0) ^ 2 + κ * M' * (2 * (1 + M0) + 1 / 2)) / 2 +
        (2 * N * κ + κ * M' / 2) / 2 * S) * w ^ (ε - 1) * (2 * w ^ 2) := by ring

/-- The slow curve's sum is at most 2 B w for 0 < w ≤ ρ/2. -/

theorem wrong_slow_ev_bound {n N c w : ℝ} (hc : 0 < c) (hN : 1 < N) (hden : ∀ j : ℕ, 2 ≤ j → c * j ≤ |N - j|)
    (hw : 0 < w) (hwρ : w ≤ slowRho n N c / 2) : 2 * slowB N * w < |ev (ser (echoA n N)) w| := by
  have hρ := slowRho_pos (n := n) hc hN
  have hcoef : ∀ i, |coeff i (ser (echoA n N))| * slowRho n N c ^ i ≤ slowB N * slowRho n N c := fun i => by
    rw [coeff_ser_eq]
    have := slow_bound (n := n) hc hN hden i
    have h2 : |echoA n N i| * slowRho n N c ^ i ≤ ∑ l ∈ range (i + 2), |echoA n N l| * slowRho n N c ^ l :=
      Finset.single_le_sum (f := fun l => |echoA n N l| * slowRho n N c ^ l) (fun l _ => by positivity)
        (mem_range.mpr (by omega))
    linarith
  have := abs_ev_le hρ (f := ser (echoA n N)) (by rw [coeff_ser_eq, echoA_zero]) hcoef (x := w)
    (by rw [abs_of_pos hw]; linarith)
  rw [abs_of_pos hw] at this
  calc _ ≤ 2 * (slowB N * slowRho n N c) * w / slowRho n N c := this
    _ = 2 * slowB N * w := by field_simp

/-- The plane form of a solution of dχ/dy = `fld` in the cone: ψ = 1 − χ(1 + w) solves the plane system and is positive. -/

theorem wrong_plane_from_cone {κ N b w2 : ℝ} {χ : ℝ → ℝ} (hκ0 : 0 ≤ κ) (hw2b : w2 ≤ b - 1)
    (hf : ∀ y ∈ Set.Ioc 1 b, HasDerivWithinAt χ (fld κ N y (χ y)) (Set.Ioc 1 b) y)
    (hcone : ∀ y ∈ Set.Ioc 1 b, 0 < χ y ∧ y * χ y < 1 ∧ 0 < gg y (χ y)) :
    (∀ w ∈ Set.Ioo 0 w2, HasDerivAt (fun w => 1 - χ (1 + w)) (-fld κ N (1 + w) (χ (1 + w))) w) ∧
    (∀ w ∈ Set.Ioo 0 w2, (w * (w + 2) + κ * (w + (1 - χ (1 + w))) ^ 2) * (-fld κ N (1 + w) (χ (1 + w))) =
      2 * N * ((1 + w) * (1 - χ (1 + w)) - w)) ∧
    (∀ w ∈ Set.Ioo 0 w2, 1 - χ (1 + w) < 0) := by
  have hmem1 : ∀ w ∈ Set.Ioc 0 w2, 1 + w ∈ Set.Ioc 1 b := fun w hw =>
    ⟨by linarith [hw.1], by linarith [hw.2]⟩
  refine ⟨?_, ?_, ?_⟩
  · intro w hw
    have hw' : w ∈ Set.Ioc 0 w2 := ⟨hw.1, hw.2.le⟩
    have h1 : HasDerivWithinAt (fun w : ℝ => 1 + w) 1 (Set.Ioc 0 w2) w := (hasDerivWithinAt_id w _).const_add 1
    have hmaps : Set.MapsTo (fun w : ℝ => 1 + w) (Set.Ioc 0 w2) (Set.Ioc 1 b) := fun w hw => hmem1 w hw
    have h2 := (hf (1 + w) (hmem1 w hw')).scomp w h1 hmaps
    have h3 := h2.const_sub 1
    have h4 : HasDerivWithinAt (fun w => 1 - χ (1 + w)) (-fld κ N (1 + w) (χ (1 + w))) (Set.Ioc 0 w2) w := by
      refine h3.congr_deriv ?_
      simp
    exact h4.hasDerivAt (Ioc_mem_nhds hw.1 hw.2)
  · intro w hw
    have hwp : 0 < w := hw.1
    have hD : 0 < w * (w + 2) + κ * (w + (1 - χ (1 + w))) ^ 2 := by positivity
    have e := fld_eq κ N w (1 - χ (1 + w))
    have hχ : 1 - (1 - χ (1 + w)) = χ (1 + w) := by ring
    rw [hχ] at e
    rw [e]
    unfold planeField
    field_simp
  · intro w hw
    obtain ⟨h0, h1, -⟩ := hcone (1 + w) (hmem1 w ⟨hw.1, hw.2.le⟩)
    have hwp : 0 < w := hw.1
    nlinarith

/-- **The center's curve is C w^N away from the slow curve.** For n > 1, N > n/2, N > 1 not whole, the plane solution of
`center_reaches_cone` has ψ_c − ψ₀ = C w^N (1 + o(1)) at the node: (ψ_c − ψ₀)/w^N has a limit C at 0⁺ and is bounded between two
exponentials (so it vanishes nowhere or everywhere). ψ_c = 1 − χ(1 + w), ψ₀ the sum of the slow series. No tangency is assumed: it
comes from (S4) through `cone_s_decay`. -/

theorem wrong_center_curve_deviation {n N : ℝ} (hn : 1 < n) (hN : n / 2 < N) (hN1 : 1 < N) (hint : ∀ k : ℕ, N ≠ k) :
    ∃ b : ℝ, 1 < b ∧ ∃ χ : ℝ → ℝ,
      (∀ y ∈ Set.Ioc 1 b, HasDerivWithinAt χ (fld (2 * N / n - 1) N y (χ y)) (Set.Ioc 1 b) y) ∧
      (∀ y ∈ Set.Ioc 1 b, 0 < χ y ∧ y * χ y < 1 ∧ 0 < gg y (χ y)) ∧
      ∃ ε L w1 : ℝ, 0 < ε ∧ 0 ≤ L ∧ 0 < w1 ∧
        (∀ v ∈ Set.Ioo 0 w1, ∀ w ∈ Set.Ioo 0 v,
          (((1 - χ (1 + v)) - ev (ser (echoA n N)) v) / v ^ N) ^ 2 * Real.exp (2 * (L / ε * (v ^ ε - w ^ ε))) ≤
              (((1 - χ (1 + w)) - ev (ser (echoA n N)) w) / w ^ N) ^ 2 ∧
          (((1 - χ (1 + w)) - ev (ser (echoA n N)) w) / w ^ N) ^ 2 ≤
              (((1 - χ (1 + v)) - ev (ser (echoA n N)) v) / v ^ N) ^ 2 * Real.exp (2 * (L / ε * (v ^ ε - w ^ ε)))) ∧
        ∃ C : ℝ, Filter.Tendsto (fun w => ((1 - χ (1 + w)) - ev (ser (echoA n N)) w) / w ^ N) (𝓝[>] 0) (𝓝 C) := by
  have hN0 : 0 < N := by linarith
  have hn0 : 0 < n := by linarith
  obtain ⟨a, ha, h2a, x₁, hx₁, hρ, hcurve, χ, hχb, hode, hcone, hψ⟩ := center_reaches_cone hn hN
  have hb1 : 1 < yc n a x₁ := (hcurve x₁ ⟨hx₁, le_rfl⟩).1
  obtain ⟨T, w_a, hwa, hT⟩ := cone_s_decay hn hN hb1 hode hcone
  refine ⟨yc n a x₁, hb1, χ, hode, hcone, ?_⟩
  obtain ⟨c, hc, hcgap⟩ := exists_gap hN1 hint
  have hden : ∀ j : ℕ, 2 ≤ j → c * j ≤ |N - j| := fun j _ => hcgap j
  have hκ0 : 0 ≤ 2 * N / n - 1 := by rw [sub_nonneg, le_div_iff₀ hn0]; linarith
  have hκ' : kap n N = 2 * N / n - 1 := rfl
  have hρ0 : 0 < slowRho n N c := slowRho_pos hc hN1
  have hε0 : 0 < (n - 1) / (2 * (n + 1)) := by
    have : 0 < n - 1 := by linarith
    positivity
  have hε1 : (n - 1) / (2 * (n + 1)) ≤ 1 := by
    rw [div_le_one (by positivity)]; linarith
  have hB0 : 0 < slowB N := slowB_pos hN1
  obtain ⟨w2, hw2pos, hw2a, hw2b, hw2ρ, hw21⟩ : ∃ w2 : ℝ, 0 < w2 ∧ w2 ≤ w_a ∧ w2 ≤ yc n a x₁ - 1 ∧
      w2 ≤ slowRho n N c / 2 ∧ w2 ≤ 1 :=
    ⟨min (min w_a (yc n a x₁ - 1)) (min (slowRho n N c / 2) 1),
      lt_min (lt_min hwa (by linarith)) (lt_min (by positivity) one_pos),
      (min_le_left _ _).trans (min_le_left _ _), (min_le_left _ _).trans (min_le_right _ _),
      (min_le_right _ _).trans (min_le_left _ _), (min_le_right _ _).trans (min_le_right _ _)⟩
  obtain ⟨hΨd, hΨe, hΨpos⟩ := plane_from_cone (κ := 2 * N / n - 1) (N := N) hκ0 hw2b hode hcone
  have hcurve0 := fun w (hw : w ∈ Set.Ioo 0 w2) => slow_curve (n := n) hc hN1 hden
    (by rw [abs_of_pos hw.1]; linarith [hw.2] : |w| < slowRho n N c)
  have hb0 : ∀ w ∈ Set.Ioo 0 w2, |ev (ser (echoA n N)) w| ≤ 2 * slowB N * w := fun w hw =>
    slow_ev_bound hc hN1 hden hw.1 (hw.2.le.trans hw2ρ)
  have hzz : ∀ w ∈ Set.Ioo 0 w2, (1 - χ (1 + w) - ev (ser (echoA n N)) w) ^ 2 ≤
      (2 * |T| + 2 * (2 * slowB N) ^ 2) * w ^ (1 + (n - 1) / (2 * (n + 1))) := by
    intro w hw
    have hwp : 0 < w := hw.1
    have h1 := hT w ⟨hw.1, hw.2.le.trans hw2a⟩
    have h2 := hb0 w hw
    have hrp : w ^ (1 + (n - 1) / (2 * (n + 1))) = w * w ^ ((n - 1) / (2 * (n + 1))) := by
      rw [Real.rpow_add hwp, Real.rpow_one]
    have hwε : w ≤ w ^ ((n - 1) / (2 * (n + 1))) := by
      have := Real.rpow_le_rpow_of_exponent_ge hwp (hw.2.le.trans hw21) hε1
      simpa using this
    have hw2' : w ^ 2 ≤ w ^ (1 + (n - 1) / (2 * (n + 1))) := by rw [hrp]; nlinarith
    have hp0 : (ev (ser (echoA n N)) w) ^ 2 ≤ (2 * slowB N) ^ 2 * w ^ 2 := by
      rw [← sq_abs]
      calc |ev (ser (echoA n N)) w| ^ 2 ≤ (2 * slowB N * w) ^ 2 := pow_le_pow_left₀ (abs_nonneg _) h2 2
        _ = (2 * slowB N) ^ 2 * w ^ 2 := by ring
    have hTle : T * w ^ (1 + (n - 1) / (2 * (n + 1))) ≤ |T| * w ^ (1 + (n - 1) / (2 * (n + 1))) :=
      mul_le_mul_of_nonneg_right (le_abs_self T) (Real.rpow_nonneg hwp.le _)
    have hsq : (1 - χ (1 + w) - ev (ser (echoA n N)) w) ^ 2 ≤
        2 * (1 - χ (1 + w)) ^ 2 + 2 * (ev (ser (echoA n N)) w) ^ 2 := by
      nlinarith [sq_nonneg (1 - χ (1 + w) + ev (ser (echoA n N)) w)]
    have hq : (2 * slowB N) ^ 2 * w ^ 2 ≤ (2 * slowB N) ^ 2 * w ^ (1 + (n - 1) / (2 * (n + 1))) :=
      mul_le_mul_of_nonneg_left hw2' (sq_nonneg _)
    nlinarith
  have hbd : ∀ w ∈ Set.Ioo 0 w2, |(2 * N * (1 + w) - (2 * N / n - 1) * (2 * (w + ev (ser (echoA n N)) w) +
        (1 - χ (1 + w) - ev (ser (echoA n N)) w)) * ev (d⁄dX (ser (echoA n N))) w) /
        (w * (w + 2) + (2 * N / n - 1) * ((w + ev (ser (echoA n N)) w) + (1 - χ (1 + w) - ev (ser (echoA n N)) w)) ^ 2) -
          N / w| ≤ ((N + 2 * N * (2 * N / n - 1) * (1 + 2 * slowB N) ^ 2 + (2 * N / n - 1) * (N * (2 * (2 * slowB N) + 1)) *
            (2 * (1 + 2 * slowB N) + 1 / 2)) / 2 + (2 * N * (2 * N / n - 1) + (2 * N / n - 1) * (N * (2 * (2 * slowB N) + 1)) / 2) / 2 *
            (2 * |T| + 2 * (2 * slowB N) ^ 2)) * w ^ ((n - 1) / (2 * (n + 1)) - 1) := by
    intro w hw
    have hwp : 0 < w := hw.1
    have hu0 : |w + ev (ser (echoA n N)) w| ≤ (1 + 2 * slowB N) * w := by
      calc |w + ev (ser (echoA n N)) w| ≤ |w| + |ev (ser (echoA n N)) w| := abs_add_le _ _
        _ ≤ w + 2 * slowB N * w := by rw [abs_of_pos hwp]; linarith [hb0 w hw]
        _ = (1 + 2 * slowB N) * w := by ring
    have he0 : (w * (w + 2) + (2 * N / n - 1) * (w + ev (ser (echoA n N)) w) ^ 2) *
        ev (d⁄dX (ser (echoA n N))) w = 2 * N * ((1 + w) * ev (ser (echoA n N)) w - w) := by
      have := (hcurve0 w hw).2; rwa [hκ'] at this
    have hp : |ev (d⁄dX (ser (echoA n N))) w| ≤ N * (2 * (2 * slowB N) + 1) := by
      have := deriv_bound hκ0 hwp (hb0 w hw) he0 hN0
      refine this.trans ?_
      have hw1' : w ≤ 1 := hw.2.le.trans hw21
      gcongr
      nlinarith
    exact pow_bound hκ0 hN0 hwp (hw.2.le.trans hw21) hε1 (by positivity) (by positivity) (by positivity) hu0
      (hzz w hw) hp
  have hC := deviation_pow (κ := 2 * N / n - 1) (N := N) (w1 := w2) (ε := (n - 1) / (2 * (n + 1)))
    (L := (N + 2 * N * (2 * N / n - 1) * (1 + 2 * slowB N) ^ 2 + (2 * N / n - 1) * (N * (2 * (2 * slowB N) + 1)) *
            (2 * (1 + 2 * slowB N) + 1 / 2)) / 2 + (2 * N * (2 * N / n - 1) + (2 * N / n - 1) * (N * (2 * (2 * slowB N) + 1)) / 2) / 2 *
            (2 * |T| + 2 * (2 * slowB N) ^ 2))
    (ψ0 := ev (ser (echoA n N))) (ψ0' := fun w => ev (d⁄dX (ser (echoA n N))) w)
    (ψ := fun w => 1 - χ (1 + w)) (ψ' := fun w => -fld (2 * N / n - 1) N (1 + w) (χ (1 + w))) hN1 hε0
    (by positivity) hw2pos
    (fun w hw => (hcurve0 w hw).1) (fun w hw => by have := (hcurve0 w hw).2; rwa [hκ'] at this)
    hΨd hΨe (fun w hw => by have := hw.1; positivity) hbd
  exact ⟨(n - 1) / (2 * (n + 1)), _, w2, hε0, by positivity, hw2pos, hC⟩

end

end DSS.EchoFreeCapstone
