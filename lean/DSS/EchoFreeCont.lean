import Mathlib
import DSS.EchoFreeStart

/-!
# Theorem 1, step 2: the center's series depend continuously on the datum a (proof/FORMAL.md row 85; #1329)

For n > 1 the built series `bS`, `cS`, `pS`, `mS` of `DSS/CentreExist.lean` have coefficients that are continuous in a, and the sums
of `DSS/EchoFreeCenter.lean` are jointly continuous in (a, x) for |x| ≤ r near a given a₀ (`center_ev_joint`). So the start of the center's
curve in the cone is uniform in a near a₀ (`center_start_unif`): one x₁ and one δ such that every a with |a − a₀| < δ has, for 0 < x ≤ x₁,
x < c, 0 < χ, y χ < 1, g > 0 and dy/dx < 0, and a ↦ (y, χ)(x₁) is continuous at a₀.

* `coeff_cont_built`: each coefficient of bS, cS, pS, mS is a continuous function of a (induction on the stages `st`; every coefficient
  at order k + 2 is a polynomial in the lower ones, `bval`, `cval`, `pval`, `mval`).
* `ev_joint`: sums of series with continuous coefficients and a summable geometric bound on a set of a are jointly continuous.
* `center_ev_joint`: the bounds of `coeff_bound` give this for cS, its derivative, pS, mS and the three shifted series of `Ec`.
* `center_start_unif`: the conditions of `center_start` at the point (a₀, 0) are open, so they hold on a box.

No hypothesis. Not in Lean: nothing here depends on the physics, only on the recursion of the note.
-/

namespace DSS.EchoFreeCont

open PowerSeries Finset DSS.CentreSeries DSS.EchoFreeCenter DSS.EchoFreeStart
open scoped PowerSeries Topology
open Filter

noncomputable section

/-- Every coefficient of F a is continuous in a. -/
def CC (F : ℝ → ℝ⟦X⟧) : Prop := ∀ i, Continuous fun a => coeff i (F a)

theorem coeff_cont_built (n : ℝ) (i : ℕ) :
    Continuous (fun a => coeff i (bS n a)) ∧ Continuous (fun a => coeff i (cS n a)) ∧
    Continuous (fun a => coeff i (pS n a)) ∧ Continuous (fun a => coeff i (mS n a)) := by
  have cadd : ∀ F G : ℝ → ℝ⟦X⟧, CC F → CC G → CC (fun a => F a + G a) := fun F G hF hG i => by
    simp only [map_add]; exact (hF i).add (hG i)
  have csub : ∀ F G : ℝ → ℝ⟦X⟧, CC F → CC G → CC (fun a => F a - G a) := fun F G hF hG i => by
    simp only [map_sub]; exact (hF i).sub (hG i)
  have cmul : ∀ F G : ℝ → ℝ⟦X⟧, CC F → CC G → CC (fun a => F a * G a) := fun F G hF hG i => by
    simp only [coeff_mul]
    exact continuous_finsetSum _ fun q _ => (hF _).mul (hG _)
  have cC : ∀ (c : ℝ) (F : ℝ → ℝ⟦X⟧), CC F → CC (fun a => C c * F a) := fun c F hF i => by
    simp only [coeff_C_mul]; exact (hF i).const_mul c
  have cconst : ∀ G : ℝ⟦X⟧, CC (fun _ => G) := fun G i => continuous_const
  have cmid : ∀ (k : ℕ) (F G : ℝ → ℝ⟦X⟧), CC F → CC G → Continuous fun a => mid k (F a) (G a) :=
    fun k F G hF hG => continuous_finsetSum _ fun q _ => (hF _).mul (hG _)
  have csumd : ∀ (k : ℕ) (F G : ℝ → ℝ⟦X⟧), CC F → CC G → Continuous fun a => sumd k (F a) (G a) :=
    fun k F G hF hG => continuous_finsetSum _ fun q _ => (hF _).mul ((hG _).mul continuous_const)
  have cpow2 : ∀ F : ℝ → ℝ⟦X⟧, CC F → CC (fun a => F a ^ 2) := fun F hF => by
    have := cmul F F hF hF
    simpa only [pow_two] using this
  have vals : ∀ (k : ℕ) (B Cc P M : ℝ → ℝ⟦X⟧), CC B → CC Cc → CC P → CC M →
      Continuous (fun a => bval n k (B a) (P a) (M a)) ∧ Continuous (fun a => cval n k (B a) (Cc a) (P a) (M a)) ∧
      Continuous (fun a => pval n k (B a) (Cc a) (P a) (M a)) ∧
      Continuous (fun a => mval n k (B a) (Cc a) (P a) (M a)) := by
    intro k B Cc P M hB hC hP hM
    have hB1 : CC (fun a => B a - 1) := csub _ _ hB (cconst 1)
    have hPM : CC (fun a => P a + M a) := cadd _ _ hP hM
    have hP2M2 : CC (fun a => P a ^ 2 + M a ^ 2) := cadd _ _ (cpow2 _ hP) (cpow2 _ hM)
    have hG : CC (fun a => Gs n (B a) (Cc a)) := by
      unfold Gs; exact cC _ _ (cmul _ _ hC hB1)
    have m1 := cmid k P P hP hP
    have m2 := cmid k M M hM hM
    have m3 := cmid k B (fun a => P a ^ 2 + M a ^ 2) hB hP2M2
    have m4 := cmid k B (fun a => B a - 1) hB hB1
    have m5 := cmid k Cc (fun a => B a - 1) hC hB1
    have m6 := cmid k (fun a => Gs n (B a) (Cc a)) P hG hP
    have m7 := cmid k Cc P hC hP
    have m8 := cmid k Cc (fun a => P a + M a) hC hPM
    have m9 := cmid k (fun a => Gs n (B a) (Cc a)) M hG hM
    have m10 := cmid k Cc M hC hM
    have s1 := csumd k Cc P hC hP
    have s2 := csumd k Cc M hC hM
    have hbv : Continuous (fun a => bval n k (B a) (P a) (M a)) := by
      unfold bval Zb; fun_prop
    have hR3 : Continuous (fun a => R3 n k (B a) (Cc a) (P a) (M a)) := by
      unfold R3; have := hP 0; have := hP (k + 1); fun_prop
    have hR4 : Continuous (fun a => R4 n k (B a) (Cc a) (P a) (M a)) := by
      unfold R4; have := hM (k + 1); fun_prop
    refine ⟨hbv, ?_, ?_, ?_⟩
    · unfold cval; fun_prop
    · unfold pval; fun_prop
    · unfold mval; fun_prop
  have stage : ∀ k : ℕ, CC (fun a => (st n a (k + 2)).1) ∧ CC (fun a => (st n a (k + 2)).2.1) ∧
      CC (fun a => (st n a (k + 2)).2.2.1) ∧ CC (fun a => (st n a (k + 2)).2.2.2) := by
    intro k
    induction k with
    | zero =>
      refine ⟨cconst 1, cconst 1, fun i => ?_, fun i => ?_⟩
      · show Continuous fun a => coeff i (C a * X : ℝ⟦X⟧)
        simp only [coeff_C_mul]; exact continuous_id.mul continuous_const
      · show Continuous fun a => coeff i (-(C a * X) : ℝ⟦X⟧)
        simp only [map_neg, coeff_C_mul]; exact (continuous_id.mul continuous_const).neg
    | succ k ih =>
      obtain ⟨hB, hC, hP, hM⟩ := ih
      obtain ⟨v1, v2, v3, v4⟩ := vals k _ _ _ _ hB hC hP hM
      refine ⟨fun i => ?_, fun i => ?_, fun i => ?_, fun i => ?_⟩
      · show Continuous fun a => coeff i ((stepSt n k (st n a (k + 2))).1)
        simp only [stepSt, map_add, coeff_C_mul, coeff_X_pow]
        exact (hB i).add (v1.mul continuous_const)
      · show Continuous fun a => coeff i ((stepSt n k (st n a (k + 2))).2.1)
        simp only [stepSt, map_add, coeff_C_mul, coeff_X_pow]
        exact (hC i).add (v2.mul continuous_const)
      · show Continuous fun a => coeff i ((stepSt n k (st n a (k + 2))).2.2.1)
        simp only [stepSt, map_add, coeff_C_mul, coeff_X_pow]
        exact (hP i).add (v3.mul continuous_const)
      · show Continuous fun a => coeff i ((stepSt n k (st n a (k + 2))).2.2.2)
        simp only [stepSt, map_add, coeff_C_mul, coeff_X_pow]
        exact (hM i).add (v4.mul continuous_const)
  rcases i with _ | k
  · simp only [bS, cS, pS, mS, coeff_mk]
    refine ⟨?_, ?_, ?_, ?_⟩ <;> simp [st] <;> exact continuous_const
  · obtain ⟨hB, hC, hP, hM⟩ := stage k
    simp only [bS, cS, pS, mS, coeff_mk]
    exact ⟨hB (k + 1), hC (k + 1), hP (k + 1), hM (k + 1)⟩

/-- A series family with locally uniform geometric bounds and continuous coefficients has a jointly continuous sum. -/
theorem ev_joint {F : ℝ → ℝ⟦X⟧} {s : Set ℝ} {r : ℝ} {u : ℕ → ℝ} (hc : ∀ i, Continuous fun a => coeff i (F a))
    (hu : Summable u) (hb : ∀ a ∈ s, ∀ i, |coeff i (F a)| * r ^ i ≤ u i) :
    ContinuousOn (fun p : ℝ × ℝ => ev (F p.1) p.2) (s ×ˢ Metric.closedBall (0 : ℝ) r) := by
  unfold ev
  refine continuousOn_tsum (u := u) (fun i => ?_) hu (fun i p hp => ?_)
  · exact ((hc i).comp continuous_fst).mul (continuous_snd.pow i) |>.continuousOn
  · obtain ⟨ha, hx⟩ := hp
    have hx' : |p.2| ≤ r := by simpa [Real.dist_eq] using hx
    rw [Real.norm_eq_abs, abs_mul, abs_pow]
    exact le_trans (mul_le_mul_of_nonneg_left (pow_le_pow_left₀ (abs_nonneg _) hx' i) (abs_nonneg _)) (hb p.1 ha i)

theorem center_ev_joint {n a₀ : ℝ} (hn : 1 < n) :
    ∃ r δ : ℝ, 0 < r ∧ 0 < δ ∧ δ ≤ 1 ∧ (∀ a, |a - a₀| < δ → 4 * r ≤ rho0 n a) ∧
      ContinuousOn (fun p : ℝ × ℝ => ev (cS n p.1) p.2) (Metric.ball a₀ δ ×ˢ Metric.closedBall (0 : ℝ) r) ∧
      ContinuousOn (fun p : ℝ × ℝ => ev (d⁄dX (cS n p.1)) p.2) (Metric.ball a₀ δ ×ˢ Metric.closedBall (0 : ℝ) r) ∧
      ContinuousOn (fun p : ℝ × ℝ => ev (pS n p.1) p.2) (Metric.ball a₀ δ ×ˢ Metric.closedBall (0 : ℝ) r) ∧
      ContinuousOn (fun p : ℝ × ℝ => ev (mS n p.1) p.2) (Metric.ball a₀ δ ×ˢ Metric.closedBall (0 : ℝ) r) ∧
      ContinuousOn (fun p : ℝ × ℝ => ev (sh (pS n p.1)) p.2) (Metric.ball a₀ δ ×ˢ Metric.closedBall (0 : ℝ) r) ∧
      ContinuousOn (fun p : ℝ × ℝ => ev (sh (mS n p.1)) p.2) (Metric.ball a₀ δ ×ˢ Metric.closedBall (0 : ℝ) r) ∧
      ContinuousOn (fun p : ℝ × ℝ => ev (sh (sh (pS n p.1 + mS n p.1))) p.2)
        (Metric.ball a₀ δ ×ˢ Metric.closedBall (0 : ℝ) r) := by
  obtain ⟨ρm, hρm⟩ : ∃ ρm : ℝ, ρm = X0 n / (4 * (|a₀| + 2)) := ⟨_, rfl⟩
  have hX := X0_pos hn
  have hρm0 : 0 < ρm := by rw [hρm]; positivity
  refine ⟨ρm / 4, 1, by positivity, one_pos, le_rfl, fun a ha => ?_, ?_⟩
  · have h1 : |a| < |a₀| + 1 := by
      have := abs_sub_abs_le_abs_sub a a₀
      linarith
    have : rho0 n a = X0 n / (4 * (|a| + 1)) := rfl
    have h2 : 4 * (ρm / 4) ≤ rho0 n a := by
      rw [this, hρm]
      have : 4 * (X0 n / (4 * (|a₀| + 2)) / 4) = X0 n / (4 * (|a₀| + 2)) := by ring
      rw [this]
      apply div_le_div_of_nonneg_left hX.le (by positivity)
      linarith
    exact h2
  · have hρa : ∀ a, |a - a₀| < 1 → ρm ≤ rho0 n a := fun a ha => by
      have h1 : |a| < |a₀| + 1 := by
        have := abs_sub_abs_le_abs_sub a a₀
        linarith
      show ρm ≤ X0 n / (4 * (|a| + 1))
      rw [hρm]
      apply div_le_div_of_nonneg_left hX.le (by positivity)
      linarith
    have hsh : ∀ (f : ℝ⟦X⟧) (M a : ℝ), |a - a₀| < 1 → (∀ i, |coeff i f| * rho0 n a ^ i ≤ M) →
        ∀ j i : ℕ, |coeff (i + j) f| * (ρm / 4) ^ i ≤ M / ρm ^ j * (1 / 4) ^ i := by
      intro f M a ha hM j i
      have hρ := hρa a ha
      have hρ0 : 0 < rho0 n a := lt_of_lt_of_le hρm0 hρ
      have h1 := hM (i + j)
      have hM0 : 0 ≤ M := le_trans (by positivity) h1
      have h2 : |coeff (i + j) f| * rho0 n a ^ i ≤ M / rho0 n a ^ j := by
        rw [le_div_iff₀ (by positivity)]
        calc |coeff (i + j) f| * rho0 n a ^ i * rho0 n a ^ j = |coeff (i + j) f| * rho0 n a ^ (i + j) := by
              rw [pow_add]; ring
          _ ≤ M := h1
      have h3 : M / rho0 n a ^ j ≤ M / ρm ^ j :=
        div_le_div_of_nonneg_left hM0 (by positivity) (pow_le_pow_left₀ hρm0.le hρ j)
      have h4 : (ρm / 4) ^ i ≤ rho0 n a ^ i * (1 / 4) ^ i := by
        rw [← mul_pow]; exact pow_le_pow_left₀ (by positivity) (by linarith) i
      calc |coeff (i + j) f| * (ρm / 4) ^ i ≤ |coeff (i + j) f| * (rho0 n a ^ i * (1 / 4) ^ i) :=
            mul_le_mul_of_nonneg_left h4 (abs_nonneg _)
        _ = (|coeff (i + j) f| * rho0 n a ^ i) * (1 / 4) ^ i := by ring
        _ ≤ (M / ρm ^ j) * (1 / 4) ^ i := by gcongr; exact h2.trans h3
    have hgeo : ∀ K : ℝ, Summable fun i : ℕ => K * (1 / 4 : ℝ) ^ i := fun K =>
      (summable_geometric_of_lt_one (by norm_num) (by norm_num)).mul_left K
    have hgeo' : ∀ K : ℝ, Summable fun i : ℕ => K * (((i : ℝ) + 1) * (1 / 4 : ℝ) ^ i) := fun K => by
      refine Summable.mul_left _ ?_
      have h1 := summable_pow_mul_geometric_of_norm_lt_one 1 (r := (1 / 4 : ℝ)) (by norm_num)
      have h2 := summable_geometric_of_lt_one (r := (1 / 4 : ℝ)) (by norm_num) (by norm_num)
      simpa [add_mul] using h1.add h2
    have hb := fun a (ha : |a - a₀| < 1) => (coeff_bound hn (built_rec n a))
    have hS : ∀ a ∈ Metric.ball a₀ 1, |a - a₀| < 1 := fun a ha => by simpa [Real.dist_eq] using ha
    refine ⟨?_, ?_, ?_, ?_, ?_, ?_, ?_⟩
    · refine ev_joint (u := fun i => 2 * (1 / 4) ^ i) (fun i => (coeff_cont_built n i).2.1) (hgeo 2)
        (fun a ha i => ?_)
      simpa using hsh (cS n a) 2 a (hS a ha) (fun i => (hb a (hS a ha) i).2.1) 0 i
    · refine ev_joint (F := fun a => d⁄dX (cS n a)) (u := fun i => 2 / ρm ^ 1 * (((i : ℝ) + 1) * (1 / 4) ^ i))
        (fun i => ?_) (hgeo' (2 / ρm ^ 1)) (fun a ha i => ?_)
      · simp only [coeff_derivative]; exact (coeff_cont_built n (i + 1)).2.1.mul continuous_const
      · simp only [coeff_derivative]
        have := hsh (cS n a) 2 a (hS a ha) (fun i => (hb a (hS a ha) i).2.1) 1 i
        rw [abs_mul, abs_of_nonneg (by positivity : (0 : ℝ) ≤ (i : ℝ) + 1)]
        calc |coeff (i + 1) (cS n a)| * ((i : ℝ) + 1) * (ρm / 4) ^ i
            = ((i : ℝ) + 1) * (|coeff (i + 1) (cS n a)| * (ρm / 4) ^ i) := by ring
          _ ≤ ((i : ℝ) + 1) * (2 / ρm ^ 1 * (1 / 4) ^ i) := mul_le_mul_of_nonneg_left this (by positivity)
          _ = _ := by ring
    · refine ev_joint (u := fun i => 1 * (1 / 4) ^ i) (fun i => (coeff_cont_built n i).2.2.1) (hgeo 1)
        (fun a ha i => ?_)
      simpa using hsh (pS n a) 1 a (hS a ha) (fun i => (hb a (hS a ha) i).2.2.1) 0 i
    · refine ev_joint (u := fun i => 1 * (1 / 4) ^ i) (fun i => (coeff_cont_built n i).2.2.2) (hgeo 1)
        (fun a ha i => ?_)
      simpa using hsh (mS n a) 1 a (hS a ha) (fun i => (hb a (hS a ha) i).2.2.2) 0 i
    · refine ev_joint (F := fun a => sh (pS n a)) (u := fun i => 1 / ρm ^ 1 * (1 / 4) ^ i) (fun i => ?_) (hgeo _) (fun a ha i => ?_)
      · simp only [coeff_sh]; exact (coeff_cont_built n (i + 1)).2.2.1
      · simp only [coeff_sh]
        exact hsh (pS n a) 1 a (hS a ha) (fun i => (hb a (hS a ha) i).2.2.1) 1 i
    · refine ev_joint (F := fun a => sh (mS n a)) (u := fun i => 1 / ρm ^ 1 * (1 / 4) ^ i) (fun i => ?_) (hgeo _) (fun a ha i => ?_)
      · simp only [coeff_sh]; exact (coeff_cont_built n (i + 1)).2.2.2
      · simp only [coeff_sh]
        exact hsh (mS n a) 1 a (hS a ha) (fun i => (hb a (hS a ha) i).2.2.2) 1 i
    · refine ev_joint (F := fun a => sh (sh (pS n a + mS n a))) (u := fun i => 2 / ρm ^ 2 * (1 / 4) ^ i) (fun i => ?_) (hgeo _) (fun a ha i => ?_)
      · simp only [coeff_sh, map_add]; exact (coeff_cont_built n (i + 1 + 1)).2.2.1.add (coeff_cont_built n (i + 1 + 1)).2.2.2
      · simp only [coeff_sh, map_add]
        have h1 := hsh (pS n a) 1 a (hS a ha) (fun i => (hb a (hS a ha) i).2.2.1) 2 i
        have h2 := hsh (mS n a) 1 a (hS a ha) (fun i => (hb a (hS a ha) i).2.2.2) 2 i
        calc |coeff (i + 1 + 1) (pS n a) + coeff (i + 1 + 1) (mS n a)| * (ρm / 4) ^ i
            ≤ (|coeff (i + 1 + 1) (pS n a)| + |coeff (i + 1 + 1) (mS n a)|) * (ρm / 4) ^ i :=
              mul_le_mul_of_nonneg_right (abs_add_le _ _) (by positivity)
          _ = |coeff (i + 1 + 1) (pS n a)| * (ρm / 4) ^ i + |coeff (i + 1 + 1) (mS n a)| * (ρm / 4) ^ i := by ring
          _ ≤ 1 / ρm ^ 2 * (1 / 4) ^ i + 1 / ρm ^ 2 * (1 / 4) ^ i := add_le_add h1 h2
          _ = 2 / ρm ^ 2 * (1 / 4) ^ i := by ring

/-- **The start in the cone, uniform in a near a₀.** -/
theorem center_start_unif {n a₀ : ℝ} (hn : 1 < n) (ha₀ : 0 < a₀) :
    ∃ δ x₁ : ℝ, 0 < δ ∧ 0 < x₁ ∧
      (∀ a, |a - a₀| < δ → 0 < a ∧ x₁ < rho0 n a ∧ ∀ x ∈ Set.Ioc 0 x₁, x < ev (cS n a) x ∧ 0 < chic n a x ∧
        yc n a x * chic n a x < 1 ∧ 0 < gg (yc n a x) (chic n a x) ∧ dyc n a x < 0) ∧
      ContinuousAt (fun a => yc n a x₁) a₀ ∧ ContinuousAt (fun a => chic n a x₁) a₀ := by
  obtain ⟨r, δ₁, hr, hδ₁, hδ1, hρ, hc, hc', hp, hm, hsp, hsm, hss⟩ := center_ev_joint (n := n) (a₀ := a₀) hn
  have hS : Metric.ball a₀ δ₁ ×ˢ Metric.closedBall (0 : ℝ) r ∈ 𝓝 (a₀, (0 : ℝ)) :=
    prod_mem_nhds (Metric.ball_mem_nhds _ hδ₁) (Metric.closedBall_mem_nhds _ hr)
  have kc := hc.continuousAt hS
  have kc' := hc'.continuousAt hS
  have kp := hp.continuousAt hS
  have km := hm.continuousAt hS
  have ksp := hsp.continuousAt hS
  have ksm := hsm.continuousAt hS
  have kss := hss.continuousAt hS
  obtain ⟨b0, c0, p0, m0⟩ := coeff_zero_built n a₀
  have hC0 : ev (cS n a₀) 0 = 1 := by rw [ev_zero, c0]
  have hE0 := Ec_zero hn ha₀
  have kEc : ContinuousAt (fun p : ℝ × ℝ => Ec n p.1 p.2) (a₀, 0) := by
    unfold Ec
    exact ((ksp.sub ksm).sub (kc.mul kss)).div (continuous_const.mul continuous_fst).continuousAt (by simp; exact ha₀.ne')
  have hnn : n / (n + 1) < 1 := by rw [div_lt_one (by linarith)]; linarith
  have hnp : 0 < n / (n + 1) := by positivity
  have e1 : ∀ᶠ p : ℝ × ℝ in 𝓝 (a₀, 0), 0 < Ec n p.1 p.2 :=
    (continuousAt_const : ContinuousAt (fun _ : ℝ × ℝ => (0 : ℝ)) (a₀, 0)).eventually_lt kEc (by simp only [hE0]; exact hnp)
  have e2 : ∀ᶠ p : ℝ × ℝ in 𝓝 (a₀, 0), ev (cS n p.1) p.2 * Ec n p.1 p.2 < 1 :=
    (kc.mul kEc).eventually_lt (continuousAt_const : ContinuousAt (fun _ : ℝ × ℝ => (1 : ℝ)) (a₀, 0))
      (by show ev (cS n a₀) 0 * Ec n a₀ 0 < 1; rw [hC0, hE0, one_mul]; exact hnn)
  have e3 : ∀ᶠ p : ℝ × ℝ in 𝓝 (a₀, 0), 0 < 2 * (ev (cS n p.1) p.2 - p.2) * Ec n p.1 p.2 - (1 - p.2 * Ec n p.1 p.2) ^ 2 := by
    have hcont : ContinuousAt (fun p : ℝ × ℝ => 2 * (ev (cS n p.1) p.2 - p.2) * Ec n p.1 p.2 - (1 - p.2 * Ec n p.1 p.2) ^ 2) (a₀, 0) :=
      ((continuousAt_const.mul (kc.sub continuous_snd.continuousAt)).mul kEc).sub
        ((continuousAt_const.sub (continuous_snd.continuousAt.mul kEc)).pow 2)
    refine (continuousAt_const : ContinuousAt (fun _ : ℝ × ℝ => (0 : ℝ)) (a₀, 0)).eventually_lt hcont ?_
    show (0 : ℝ) < 2 * (ev (cS n a₀) 0 - 0) * Ec n a₀ 0 - (1 - 0 * Ec n a₀ 0) ^ 2
    rw [hC0, hE0]
    have : 2 * (1 - 0) * (n / (n + 1)) - (1 - 0 * (n / (n + 1))) ^ 2 = (n - 1) / (n + 1) := by field_simp; ring
    rw [this]
    exact div_pos (by linarith) (by linarith)
  have e4 : ∀ᶠ p : ℝ × ℝ in 𝓝 (a₀, 0), p.2 < ev (cS n p.1) p.2 :=
    (continuous_snd.continuousAt : ContinuousAt (fun p : ℝ × ℝ => p.2) (a₀, 0)).eventually_lt kc (by simp [hC0])
  have e6 : ∀ᶠ p : ℝ × ℝ in 𝓝 (a₀, 0), ev (d⁄dX (cS n p.1)) p.2 * p.2 - ev (cS n p.1) p.2 < 0 := by
    have hcont : ContinuousAt (fun p : ℝ × ℝ => ev (d⁄dX (cS n p.1)) p.2 * p.2 - ev (cS n p.1) p.2) (a₀, 0) :=
      (kc'.mul continuous_snd.continuousAt).sub kc
    refine hcont.eventually_lt (continuousAt_const : ContinuousAt (fun _ : ℝ × ℝ => (0 : ℝ)) (a₀, 0)) ?_
    show ev (d⁄dX (cS n a₀)) 0 * 0 - ev (cS n a₀) 0 < 0
    rw [hC0]; norm_num
  obtain ⟨ε, hε, hall⟩ := Metric.eventually_nhds_iff.mp (e1.and (e2.and (e3.and (e4.and e6))))
  obtain ⟨hr1, hr2⟩ : 0 < min (ε / 2) (r / 2) ∧ 0 < min ε (min δ₁ (a₀ / 2)) :=
    ⟨lt_min (by linarith) (by linarith), lt_min hε (lt_min hδ₁ (by linarith))⟩
  have hx1 : (min (ε / 2) (r / 2)) ∈ Metric.ball (0 : ℝ) r := by
    rw [Metric.mem_ball, Real.dist_eq, sub_zero, abs_of_pos hr1]
    exact lt_of_le_of_lt (min_le_right _ _) (by linarith)
  have hnh : Metric.ball a₀ δ₁ ×ˢ Metric.ball (0 : ℝ) r ∈ 𝓝 (a₀, min (ε / 2) (r / 2)) :=
    prod_mem_nhds (Metric.ball_mem_nhds _ hδ₁) (Metric.isOpen_ball.mem_nhds hx1)
  have hsub : Metric.ball a₀ δ₁ ×ˢ Metric.ball (0 : ℝ) r ⊆ Metric.ball a₀ δ₁ ×ˢ Metric.closedBall (0 : ℝ) r :=
    Set.prod_mono subset_rfl Metric.ball_subset_closedBall
  have hcc : ContinuousAt (fun p : ℝ × ℝ => ev (cS n p.1) p.2) (a₀, min (ε / 2) (r / 2)) :=
    (hc.mono hsub).continuousAt hnh
  have hpp : ContinuousAt (fun p : ℝ × ℝ => ev (pS n p.1) p.2) (a₀, min (ε / 2) (r / 2)) :=
    (hp.mono hsub).continuousAt hnh
  have hcomp : ∀ {g : ℝ × ℝ → ℝ}, ContinuousAt g (a₀, min (ε / 2) (r / 2)) →
      ContinuousAt (fun a : ℝ => g (a, min (ε / 2) (r / 2))) a₀ := fun hg =>
    hg.comp (f := fun a : ℝ => (a, min (ε / 2) (r / 2))) (continuousAt_id.prodMk continuousAt_const)
  have h1 : ContinuousAt (fun a => yc n a (min (ε / 2) (r / 2))) a₀ := by
    unfold yc; exact (hcomp hcc).div_const _
  refine ⟨min ε (min δ₁ (a₀ / 2)), min (ε / 2) (r / 2), hr2, hr1, fun a haδ => ?_, h1, ?_⟩
  · have haε : |a - a₀| < ε := lt_of_lt_of_le haδ (min_le_left _ _)
    have haδ₁ : |a - a₀| < δ₁ := lt_of_lt_of_le haδ ((min_le_right _ _).trans (min_le_left _ _))
    have ha2 : |a - a₀| < a₀ / 2 := lt_of_lt_of_le haδ ((min_le_right _ _).trans (min_le_right _ _))
    have hapos : 0 < a := by have := (abs_lt.mp ha2).1; linarith
    have hx1ρ : min (ε / 2) (r / 2) < rho0 n a := by
      have := hρ a haδ₁
      have : min (ε / 2) (r / 2) ≤ r / 2 := min_le_right _ _
      linarith
    refine ⟨hapos, hx1ρ, fun x hx => ?_⟩
    have hx0 : 0 < x := hx.1
    have hxε : x < ε := lt_of_le_of_lt hx.2 (lt_of_le_of_lt (min_le_left _ _) (by linarith))
    have hdist : dist (a, x) (a₀, (0 : ℝ)) < ε := by
      rw [Prod.dist_eq]
      refine max_lt (by simpa [Real.dist_eq] using haε) ?_
      rw [Real.dist_eq, sub_zero, abs_of_pos hx0]; exact hxε
    obtain ⟨h1, h2, h3, h4, h6⟩ := hall hdist
    have hxρ : |x| < rho0 n a := by
      rw [abs_of_pos hx0]
      exact lt_of_le_of_lt hx.2 hx1ρ
    have hch := chic_eq hn hapos.ne' hxρ hx0.ne'
    have hy : yc n a x * chic n a x = ev (cS n a) x * Ec n a x := by
      rw [hch]; unfold yc; field_simp
    refine ⟨h4, by rw [hch]; exact mul_pos hx0 h1, by rw [hy]; exact h2, ?_, ?_⟩
    · have : gg (yc n a x) (chic n a x) = 2 * (ev (cS n a) x - x) * Ec n a x - (1 - x * Ec n a x) ^ 2 := by
        unfold gg
        rw [hch]; unfold yc; field_simp
      rw [this]; exact h3
    · unfold dyc
      exact div_neg_of_neg_of_pos h6 (by positivity)
  · unfold chic
    exact continuousAt_const.sub ((((h1.sub continuousAt_const).mul (hcomp hpp))).div continuousAt_id ha₀.ne')

end

end DSS.EchoFreeCont
