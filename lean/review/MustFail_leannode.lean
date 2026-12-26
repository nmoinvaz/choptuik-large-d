import DSS

/-!
#1329: 11 mutated statements under the proof scripts of the true ones in `DSS/EchoFreeCont.lean`, `DSS/EchoFreeFlow.lean` and
`DSS/EchoFreeSlowCont.lean` (Theorem 1 of notes/NEW_MATH.md, step 2: the center's constant is continuous between whole numbers;
proof/FORMAL.md row 85). This file must NOT compile. From `lean/`:

    lake env lean review/MustFail_leannode.lean     -- exit 1, with 11 errors

It shows that those proof scripts do not close a false goal. Each mutation changes only the statement, as the `wrong_*` name says:
`wrong_x` in namespace N breaks `N.x`. Made by copying the true theorems and changing one thing in each statement (a factor, a
hypothesis weakened, a conclusion changed). The count is Lean's. The review is in three files because the proofs are heavy (`MustFail_leannode_2.lean`: `DSS/EchoFreeUnif.lean`; `MustFail_leannode_3.lean`:
`DSS/EchoFreePole.lean`).
-/

set_option autoImplicit false

namespace DSS.EchoFreeCont

open PowerSeries Finset DSS.CentreSeries DSS.EchoFreeCenter DSS.EchoFreeStart
open scoped PowerSeries Topology
open Filter

noncomputable section

theorem wrong_coeff_cont_built (n : ℝ) (i : ℕ) :
    Continuous (fun a => coeff i (bS n a)) ∧ Continuous (fun a => coeff i (cS n a)) ∧
    Continuous (fun a => coeff i (pS n a) / a) ∧ Continuous (fun a => coeff i (mS n a)) := by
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

theorem wrong_ev_joint {F : ℝ → ℝ⟦X⟧} {s : Set ℝ} {r : ℝ} {u : ℕ → ℝ} (hc : ∀ i, Continuous fun a => coeff i (F a))
    (hu : Summable u) (hb : ∀ a ∈ s, ∀ i, |coeff i (F a)| * r ^ i ≤ u i) :
    ContinuousOn (fun p : ℝ × ℝ => ev (F p.1) p.2) (s ×ˢ Metric.closedBall (0 : ℝ) (2 * r)) := by
  unfold ev
  refine continuousOn_tsum (u := u) (fun i => ?_) hu (fun i p hp => ?_)
  · exact ((hc i).comp continuous_fst).mul (continuous_snd.pow i) |>.continuousOn
  · obtain ⟨ha, hx⟩ := hp
    have hx' : |p.2| ≤ r := by simpa [Real.dist_eq] using hx
    rw [Real.norm_eq_abs, abs_mul, abs_pow]
    exact le_trans (mul_le_mul_of_nonneg_left (pow_le_pow_left₀ (abs_nonneg _) hx' i) (abs_nonneg _)) (hb p.1 ha i)

theorem wrong_center_ev_joint {n a₀ : ℝ} (hn : 1 < n) :
    ∃ r δ : ℝ, 0 < r ∧ 0 < δ ∧ δ ≤ 1 ∧ (∀ a, |a - a₀| < δ → 8 * r ≤ rho0 n a) ∧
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

theorem wrong_center_start_unif {n a₀ : ℝ} (hn : 1 < n) (ha₀ : 0 < a₀) :
    ∃ δ x₁ : ℝ, 0 < δ ∧ 0 < x₁ ∧
      (∀ a, |a - a₀| < δ → 0 < a ∧ x₁ < rho0 n a ∧ ∀ x ∈ Set.Ioc 0 x₁, x < ev (cS n a) x ∧ 0 < chic n a x ∧
        yc n a x * chic n a x < 1 ∧ 0 < gg (yc n a x) (chic n a x) ∧ 0 < dyc n a x) ∧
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

namespace DSS.EchoFreeFlow

open Set Filter Topology DSS.EchoFreeCone

noncomputable section

theorem wrong_fld_lip_joint {κhi Nlo Nhi a b : ℝ} (ha : 0 < a) :
    ∃ K : NNReal, LipschitzOnWith K (fun p : ℝ × ℝ × ℝ × ℝ => fld p.1 p.2.1 p.2.2.1 p.2.2.2)
      (Icc 0 κhi ×ˢ Icc Nlo Nhi ×ˢ Icc a b ×ˢ Icc 0 (1 / a)) := by
  have hcd : ContDiffOn ℝ 1 (fun p : ℝ × ℝ × ℝ × ℝ => fld p.1 p.2.1 p.2.2.1 p.2.2.2)
      (Icc 0 κhi ×ˢ Icc Nlo Nhi ×ˢ Icc a b ×ˢ Icc 0 (1 / a)) := by
    unfold fld br
    refine ContDiffOn.div ?_ ?_ ?_
    · fun_prop
    · fun_prop
    · intro p hp
      have := br_pos hp.1.1 (lt_of_lt_of_le ha hp.2.2.1.1) p.2.2.2
      unfold br at this
      exact this.ne'
  have hcvx : Convex ℝ (Icc 0 κhi ×ˢ Icc Nlo Nhi ×ˢ Icc a b ×ˢ Icc 0 (1 / a)) :=
    (convex_Icc _ _).prod ((convex_Icc _ _).prod ((convex_Icc _ _).prod (convex_Icc _ _)))
  have hcpt : IsCompact (Icc 0 κhi ×ˢ Icc Nlo Nhi ×ˢ Icc a b ×ˢ Icc 0 (1 / a)) :=
    isCompact_Icc.prod (isCompact_Icc.prod (isCompact_Icc.prod isCompact_Icc))
  obtain ⟨K, hK⟩ := hcd.exists_lipschitzOnWith (by norm_num) hcvx hcpt
  exact ⟨K, hK⟩

theorem wrong_flow_compare {κhi Nlo Nhi a b : ℝ} (ha : 1 < a) :
    ∃ K : ℝ, 0 < K ∧ ∀ (c κ κ' N N' δ : ℝ) (χ χ' : ℝ → ℝ), a ≤ c → c ≤ b →
      0 ≤ κ → κ ≤ κhi → 0 ≤ κ' → κ' ≤ κhi → Nlo ≤ N → N ≤ Nhi → Nlo ≤ N' → N' ≤ Nhi →
      (∀ y ∈ Icc a c, HasDerivWithinAt χ (fld κ N y (χ y)) (Icc a c) y) →
      (∀ y ∈ Icc a c, 0 < χ y ∧ y * χ y < 1) →
      (∀ y ∈ Icc a c, HasDerivWithinAt χ' (fld κ' N' y (χ' y)) (Icc a c) y) →
      (∀ y ∈ Icc a c, 0 < χ' y ∧ y * χ' y < 1) →
      |χ c - χ' c| ≤ δ →
      ∀ y ∈ Icc a c, |χ y - χ' y| ≤ gronwallBound δ K 0 (c - y) := by
  obtain ⟨K0, hK0⟩ := fld_lip_joint (κhi := κhi) (Nlo := Nlo) (Nhi := Nhi) (a := a) (b := b) ha
  refine ⟨(K0 : ℝ) + 1, by positivity, ?_⟩
  intro c κ κ' N N' δ χ χ' hac hcb hκ0 hκ1 hκ0' hκ1' hN0 hN1 hN0' hN1' hχd hχc hχ'd hχ'c hδ
  have hy1 : ∀ y ∈ Icc a b, 1 < y := fun y hy => lt_of_lt_of_le ha hy.1
  have hsubc : Icc a c ⊆ Icc a b := Icc_subset_Icc le_rfl hcb
  have hmem : ∀ {y u : ℝ}, y ∈ Icc a b → 0 < u → y * u < 1 → u ∈ Icc 0 (1 / y) := by
    intro y u hy h0 h1
    have hyp : 0 < y := by linarith [hy1 y hy]
    exact ⟨h0.le, by rw [le_div_iff₀ hyp]; linarith⟩
  have hbox : ∀ {κ N y u : ℝ}, 0 ≤ κ → κ ≤ κhi → Nlo ≤ N → N ≤ Nhi → y ∈ Icc a b → u ∈ Icc 0 (1 / y) →
      (κ, N, y, u) ∈ Icc 0 κhi ×ˢ Icc Nlo Nhi ×ˢ Icc a b ×ˢ Icc 0 (1 / a) := by
    intro κ N y u h1 h2 h3 h4 hy hu
    refine ⟨⟨h1, h2⟩, ⟨h3, h4⟩, hy, hu.1, hu.2.trans ?_⟩
    exact one_div_le_one_div_of_le (by linarith) hy.1
  set K' : NNReal := K0 + 1 with hK'
  have hKc : ((K' : NNReal) : ℝ) = (K0 : ℝ) + 1 := by simp [hK']
  have hlip : ∀ y ∈ Icc a b, LipschitzOnWith K' (fun u => fld κ' N' y u) (Icc 0 (1 / y)) := by
    intro y hy
    refine LipschitzOnWith.of_dist_le_mul fun u hu v hv => ?_
    have := hK0.dist_le_mul _ (hbox hκ0' hκ1' hN0' hN1' hy hu) _ (hbox hκ0' hκ1' hN0' hN1' hy hv)
    have e : dist ((κ', N', y, u) : ℝ × ℝ × ℝ × ℝ) (κ', N', y, v) = dist u v := by
      simp [Prod.dist_eq]
    rw [e] at this
    refine this.trans ?_
    have : (K0 : ℝ) ≤ K' := by rw [hKc]; linarith
    exact mul_le_mul_of_nonneg_right this dist_nonneg
  set f : ℝ → ℝ := fun t => χ (-t) with hf
  set g : ℝ → ℝ := fun t => χ' (-t) with hg
  have hnh : ∀ t ∈ Ico (-c) (-a), Icc a c ∈ 𝓝[Iic (-t)] (-t) := fun t ht => by
    have hlt : a < -t := by linarith [ht.2]
    exact mem_nhdsLE_iff_exists_Icc_subset.2 ⟨a, hlt, Icc_subset_Icc le_rfl (by linarith [ht.1])⟩
  have hfd : ∀ {κ N : ℝ} {cc : ℝ → ℝ}, (∀ y ∈ Icc a c, HasDerivWithinAt cc (fld κ N y (cc y)) (Icc a c) y) →
      ∀ t ∈ Ico (-c) (-a), HasDerivWithinAt (fun t => cc (-t)) (-fld κ N (-t) (cc (-t))) (Ici t) t := by
    intro κ N cc hc t ht
    have hy : -t ∈ Icc a c := ⟨by linarith [ht.2], by linarith [ht.1]⟩
    have h1 := (hc (-t) hy).mono_of_mem_nhdsWithin (hnh t ht)
    have h2 : HasDerivWithinAt (fun t : ℝ => -t) (-1) (Ici t) t := (hasDerivWithinAt_id t (Ici t)).neg
    have hmaps : MapsTo (fun t : ℝ => -t) (Ici t) (Iic (-t)) := fun s hs => by
      simp only [mem_Iic, mem_Ici] at *; linarith
    have h3 := h1.scomp t h2 hmaps
    refine h3.congr_deriv ?_
    simp only [smul_eq_mul]; ring
  have hcont : ∀ {κ N : ℝ} {cc : ℝ → ℝ}, (∀ y ∈ Icc a c, HasDerivWithinAt cc (fld κ N y (cc y)) (Icc a c) y) →
      ContinuousOn (fun t => cc (-t)) (Icc (-c) (-a)) := by
    intro κ N cc hc
    have h1 : ContinuousOn cc (Icc a c) := fun y hy => (hc y hy).continuousWithinAt
    exact h1.comp continuousOn_neg (fun t ht => ⟨by linarith [ht.2], by linarith [ht.1]⟩)
  have key := dist_le_of_approx_trajectories_ODE_of_mem (v := fun t u => -fld κ' N' (-t) u)
    (s := fun t => Icc 0 (1 / (-t))) (K := K') (f := f) (g := g)
    (f' := fun t => -fld κ N (-t) (χ (-t))) (g' := fun t => -fld κ' N' (-t) (χ' (-t)))
    (a := -c) (b := -a) (εf := (K' : ℝ) * (|κ - κ'| + |N - N'|)) (εg := 0) (δ := δ) ?_ (hcont hχd) (hfd hχd) ?_ ?_
    (hcont hχ'd) (hfd hχ'd) ?_ ?_ ?_
  · intro y hy
    have := key (-y) ⟨by linarith [hy.2], by linarith [hy.1]⟩
    simp only [hf, hg, neg_neg, Real.dist_eq] at this
    have e : -y - -c = c - y := by ring
    rw [e, add_zero] at this
    rw [← hKc]
    exact this
  · intro t ht
    have hy : -t ∈ Icc a b := hsubc ⟨by linarith [ht.2], by linarith [ht.1]⟩
    have h := hlip (-t) hy
    refine LipschitzOnWith.of_dist_le_mul fun u hu v hv => ?_
    have := h.dist_le_mul u hu v hv
    simp only [Real.dist_eq] at this ⊢
    rw [show -fld κ' N' (-t) u - -fld κ' N' (-t) v = -(fld κ' N' (-t) u - fld κ' N' (-t) v) by ring, abs_neg]
    exact this
  · intro t ht
    have hyc : -t ∈ Icc a c := ⟨by linarith [ht.2], by linarith [ht.1]⟩
    have hy : -t ∈ Icc a b := hsubc hyc
    have hu := hmem hy (hχc (-t) hyc).1 (hχc (-t) hyc).2
    have := hK0.dist_le_mul _ (hbox hκ0 hκ1 hN0 hN1 hy hu) _ (hbox hκ0' hκ1' hN0' hN1' hy hu)
    have e : dist ((κ, N, -t, χ (-t)) : ℝ × ℝ × ℝ × ℝ) (κ', N', -t, χ (-t)) ≤ |κ - κ'| + |N - N'| := by
      simp only [Prod.dist_eq, Real.dist_eq, dist_self]
      refine max_le ?_ (max_le ?_ (by positivity))
      · linarith [abs_nonneg (N - N')]
      · linarith [abs_nonneg (κ - κ')]
    simp only [Real.dist_eq] at this ⊢
    rw [show -fld κ N (-t) (χ (-t)) - -fld κ' N' (-t) (χ (-t)) =
      -(fld κ N (-t) (χ (-t)) - fld κ' N' (-t) (χ (-t))) by ring, abs_neg]
    refine this.trans ?_
    have hK0K : (K0 : ℝ) ≤ K' := by rw [hKc]; linarith
    calc (K0 : ℝ) * dist ((κ, N, -t, χ (-t)) : ℝ × ℝ × ℝ × ℝ) (κ', N', -t, χ (-t)) ≤ K' * (|κ - κ'| + |N - N'|) := by
          exact mul_le_mul hK0K e dist_nonneg (by positivity)
      _ = _ := by ring
  · intro t ht
    have hyc : -t ∈ Icc a c := ⟨by linarith [ht.2], by linarith [ht.1]⟩
    exact hmem (hsubc hyc) (hχc (-t) hyc).1 (hχc (-t) hyc).2
  · intro t ht
    simp [hg]
  · intro t ht
    have hyc : -t ∈ Icc a c := ⟨by linarith [ht.2], by linarith [ht.1]⟩
    exact hmem (hsubc hyc) (hχ'c (-t) hyc).1 (hχ'c (-t) hyc).2
  · simpa [hf, hg, Real.dist_eq] using hδ

theorem wrong_chi_lip {κ N a b : ℝ} {χ : ℝ → ℝ} (hκ : 0 ≤ κ) (hN : 0 < N) (ha : 1 < a)
    (hd : ∀ y ∈ Icc a b, HasDerivWithinAt χ (fld κ N y (χ y)) (Icc a b) y)
    (hc : ∀ y ∈ Icc a b, 0 < χ y ∧ y * χ y < 1) {y y' : ℝ} (hy : y ∈ Icc a b) (hy' : y' ∈ Icc a b) :
    |χ y - χ y'| ≤ N / (a ^ 2 - 1) * |y - y'| := by
  have := Convex.norm_image_sub_le_of_norm_hasDerivWithin_le (f := χ) (f' := fun y => fld κ N y (χ y))
    (s := Icc a b) (C := 2 * N / (a ^ 2 - 1)) hd (fun x hx => ?_) (convex_Icc a b) hy' hy
  · simpa [Real.norm_eq_abs] using this
  · have hxp : 0 < x := by linarith [hx.1]
    obtain ⟨h0, h1⟩ := hc x hx
    rw [Real.norm_eq_abs]
    exact fld_bound hκ hN ha hx h0.le (by rw [le_div_iff₀ hxp]; linarith)

theorem wrong_flow_cont {n N0 y0 : ℝ} {Y X : ℝ → ℝ} {χ : ℝ → ℝ → ℝ} (hn : 1 < n) (hN0 : 0 < N0)
    (hY : ContinuousAt Y N0) (hX : ContinuousAt X N0) (hy0 : 1 < y0) (hy0Y : y0 < Y N0)
    (hsol : ∀ᶠ N in 𝓝 N0, n / 2 < N ∧ (∀ y ∈ Ioc 1 (Y N), HasDerivWithinAt (χ N) (fld (2 * N / n - 1) N y (χ N y)) (Ioc 1 (Y N)) y) ∧
      (∀ y ∈ Ioc 1 (Y N), 0 < χ N y ∧ y * χ N y < 1) ∧ χ N (Y N) = X N) :
    ContinuousAt (fun N => χ N y0 + 1 / (N - N0)) N0 := by
  have hn0 : 0 < n := by linarith
  obtain ⟨hnN0, -⟩ := hsol.self_of_nhds
  set κhi : ℝ := 2 * (2 * N0) / n - 1 with hκhi
  obtain ⟨K, hK, hcmp⟩ := flow_compare (κhi := κhi) (Nlo := N0 / 2) (Nhi := 2 * N0) (a := y0) (b := Y N0) hy0
  set M : ℝ := 2 * (2 * N0) / (y0 ^ 2 - 1) with hM
  have hy02 : 0 < y0 ^ 2 - 1 := by nlinarith
  have hM0 : 0 ≤ M := by positivity
  have hev : ∀ᶠ N in 𝓝 N0, N0 / 2 < N ∧ N < 2 * N0 ∧ y0 < Y N := by
    have h1 : ∀ᶠ N in 𝓝 N0, N0 / 2 < N := lt_mem_nhds (show N0 / 2 < N0 by linarith)
    have h2 : ∀ᶠ N in 𝓝 N0, N < 2 * N0 := gt_mem_nhds (show N0 < 2 * N0 by linarith)
    exact h1.and (h2.and (hY.eventually (lt_mem_nhds hy0Y)))
  set δf : ℝ → ℝ := fun N => |X N - X N0| + M * |Y N - Y N0| with hδf
  set εf : ℝ → ℝ := fun N => K * (|(2 * N / n - 1) - (2 * N0 / n - 1)| + |N - N0|) with hεf
  have hG : ContinuousAt (fun N => gronwallBound (δf N) K (εf N) (Y N0 - y0)) N0 := by
    have hform : ∀ N, gronwallBound (δf N) K (εf N) (Y N0 - y0) =
        δf N * Real.exp (K * (Y N0 - y0)) + εf N / K * (Real.exp (K * (Y N0 - y0)) - 1) := fun N => by
      rw [gronwallBound_of_K_ne_0 hK.ne']
    simp only [hform]
    have c1 : ContinuousAt δf N0 := by
      simp only [hδf]
      exact ((hX.sub continuousAt_const).abs).add (((hY.sub continuousAt_const).abs).const_mul M)
    have c2 : ContinuousAt εf N0 := by
      simp only [hεf]
      refine continuousAt_const.mul (ContinuousAt.add ?_ ?_)
      · exact (((continuousAt_const.mul continuousAt_id).div_const n).sub continuousAt_const |>.sub continuousAt_const).abs
      · exact (continuousAt_id.sub continuousAt_const).abs
    exact (c1.mul continuousAt_const).add ((c2.div_const K).mul continuousAt_const)
  have hG0 : gronwallBound (δf N0) K (εf N0) (Y N0 - y0) = 0 := by
    have h1 : δf N0 = 0 := by simp [hδf]
    have h2 : εf N0 = 0 := by simp [hεf]
    rw [h1, h2, gronwallBound_ε0_δ0]
  have hGt := hG.tendsto
  rw [hG0] at hGt
  show Tendsto (fun N => χ N y0) (𝓝 N0) (𝓝 (χ N0 y0))
  rw [tendsto_iff_dist_tendsto_zero]
  refine squeeze_zero' (Eventually.of_forall fun _ => dist_nonneg) ?_ hGt
  obtain ⟨-, hd0, hc0, hinit0⟩ := hsol.self_of_nhds
  filter_upwards [hev, hsol] with N hN hsolN
  obtain ⟨hN1, hN2, hyN⟩ := hN
  obtain ⟨hnN, hdN, hcN, hinit⟩ := hsolN
  have hN0pos : 0 < N := by linarith
  have hc1 : y0 ≤ min (Y N) (Y N0) := le_min hyN.le hy0Y.le
  have hc2 : min (Y N) (Y N0) ≤ Y N0 := min_le_right _ _
  have hsubN : Icc y0 (min (Y N) (Y N0)) ⊆ Ioc 1 (Y N) := fun y hy => ⟨by linarith [hy.1], hy.2.trans (min_le_left _ _)⟩
  have hsub0 : Icc y0 (min (Y N) (Y N0)) ⊆ Ioc 1 (Y N0) := fun y hy => ⟨by linarith [hy.1], hy.2.trans (min_le_right _ _)⟩
  have hκN : 0 ≤ 2 * N / n - 1 := by
    rw [sub_nonneg, le_div_iff₀ hn0]; linarith
  have hκ0 : 0 ≤ 2 * N0 / n - 1 := by
    rw [sub_nonneg, le_div_iff₀ hn0]; linarith
  have hκN' : 2 * N / n - 1 ≤ κhi := by
    rw [hκhi]; have : 2 * N / n ≤ 2 * (2 * N0) / n := by gcongr
    linarith
  have hκ0' : 2 * N0 / n - 1 ≤ κhi := by
    rw [hκhi]; have : 2 * N0 / n ≤ 2 * (2 * N0) / n := by gcongr; linarith
    linarith
  have hinitd : |χ N (min (Y N) (Y N0)) - χ N0 (min (Y N) (Y N0))| ≤ δf N := by
    have hlN : ∀ {y y' : ℝ}, y ∈ Icc y0 (Y N) → y' ∈ Icc y0 (Y N) → |χ N y - χ N y'| ≤ 2 * N / (y0 ^ 2 - 1) * |y - y'| :=
      fun {y y'} hy hy' => chi_lip (κ := 2 * N / n - 1) (N := N) (a := y0) (b := Y N) hκN hN0pos hy0
        (fun y hy => (hdN y ⟨by linarith [hy.1], hy.2⟩).mono (fun z hz => ⟨by linarith [hz.1], hz.2⟩))
        (fun y hy => hcN y ⟨by linarith [hy.1], hy.2⟩) hy hy'
    have hl0 : ∀ {y y' : ℝ}, y ∈ Icc y0 (Y N0) → y' ∈ Icc y0 (Y N0) → |χ N0 y - χ N0 y'| ≤ 2 * N0 / (y0 ^ 2 - 1) * |y - y'| :=
      fun {y y'} hy hy' => chi_lip (κ := 2 * N0 / n - 1) (N := N0) (a := y0) (b := Y N0) hκ0 hN0 hy0
        (fun y hy => (hd0 y ⟨by linarith [hy.1], hy.2⟩).mono (fun z hz => ⟨by linarith [hz.1], hz.2⟩))
        (fun y hy => hc0 y ⟨by linarith [hy.1], hy.2⟩) hy hy'
    have hMN : 2 * N / (y0 ^ 2 - 1) ≤ M := by rw [hM]; gcongr
    have hMN0 : 2 * N0 / (y0 ^ 2 - 1) ≤ M := by rw [hM]; gcongr; linarith
    rcases le_total (Y N) (Y N0) with h | h
    · rw [min_eq_left h, hinit]
      have h1 := hl0 (y := Y N) (y' := Y N0) ⟨hyN.le, h⟩ ⟨hy0Y.le, le_rfl⟩
      rw [hinit0] at h1
      have h2 : |χ N0 (Y N) - X N0| ≤ M * |Y N - Y N0| :=
        h1.trans (mul_le_mul_of_nonneg_right hMN0 (abs_nonneg _))
      calc |X N - χ N0 (Y N)| ≤ |X N - X N0| + |X N0 - χ N0 (Y N)| := abs_sub_le _ _ _
        _ = |X N - X N0| + |χ N0 (Y N) - X N0| := by rw [abs_sub_comm (X N0)]
        _ ≤ δf N := by simp only [hδf]; linarith
    · rw [min_eq_right h, hinit0]
      have h1 := hlN (y := Y N0) (y' := Y N) ⟨hy0Y.le, h⟩ ⟨hyN.le, le_rfl⟩
      rw [hinit] at h1
      have h2 : |χ N (Y N0) - X N| ≤ M * |Y N0 - Y N| :=
        h1.trans (mul_le_mul_of_nonneg_right hMN (abs_nonneg _))
      calc |χ N (Y N0) - X N0| ≤ |χ N (Y N0) - X N| + |X N - X N0| := abs_sub_le _ _ _
        _ ≤ δf N := by simp only [hδf]; rw [abs_sub_comm (Y N0)] at h2; linarith
  have hmain := hcmp (min (Y N) (Y N0)) (2 * N / n - 1) (2 * N0 / n - 1) N N0 (δf N) (χ N) (χ N0) hc1 hc2 hκN hκN' hκ0 hκ0'
    hN1.le hN2.le (by linarith) (by linarith)
    (fun y hy => (hdN y (hsubN hy)).mono (fun z hz => hsubN hz))
    (fun y hy => hcN y (hsubN hy))
    (fun y hy => (hd0 y (hsub0 hy)).mono (fun z hz => hsub0 hz))
    (fun y hy => hc0 y (hsub0 hy)) hinitd y0 ⟨le_rfl, hc1⟩
  rw [Real.dist_eq]
  refine hmain.trans ?_
  have hδ0 : 0 ≤ δf N := by simp only [hδf]; positivity
  have hε0 : 0 ≤ K * (|(2 * N / n - 1) - (2 * N0 / n - 1)| + |N - N0|) := by positivity
  exact gronwallBound_mono hδ0 hε0 hK.le (by linarith [hc2])

end

end DSS.EchoFreeFlow

namespace DSS.EchoFreeSlowCont

open Set PowerSeries DSS.EchoFreeCenter DSS.EchoFreeNode DSS.EchoFreeSigns DSS.EchoFreeAlgebra
open scoped PowerSeries Topology
open Filter

noncomputable section

theorem wrong_Rj_cont {n N₀ : ℝ} {a : ℕ → ℝ → ℝ} {J : ℕ} (hJ : 0 ≤ J) (ha : ∀ i < J, ContinuousAt (fun N => a i N) N₀) :
    ContinuousAt (fun N => Rj n N (fun i => a i N) J) N₀ := by
  have cfs : ∀ (s : Finset ℕ) (f : ℕ → ℝ → ℝ), (∀ i ∈ s, ContinuousAt (f i) N₀) →
      ContinuousAt (fun y => ∑ i ∈ s, f i y) N₀ := fun s f h => tendsto_finsetSum s h
  unfold Rj kap cub sq2 DSS.EchoFreeSigns.tt
  refine ContinuousAt.add ?_ ?_
  · exact (continuousAt_const.sub (continuousAt_const.mul continuousAt_id)).mul (ha (J - 1) (by omega))
  · refine ContinuousAt.mul ?_ ?_
    · exact ((continuousAt_const.mul continuousAt_id).div_const n).sub continuousAt_const
    · refine cfs _ _ fun m hm => ?_
      rw [Finset.mem_Icc] at hm
      refine ContinuousAt.mul ?_ (continuousAt_const.mul (ha (J - m + 1) (by omega)))
      refine cfs _ _ fun i hi => ?_
      rw [Finset.mem_Ioo] at hi
      exact ((ha i (by omega)).add continuousAt_const).mul ((ha (m - i) (by omega)).add continuousAt_const)

theorem wrong_echoA_cont {n N₀ : ℝ} (hN1 : 1 < N₀) (hint : ∀ k : ℕ, N₀ ≠ k + 1000) (j : ℕ) :
    ContinuousAt (fun N => echoA n N j) N₀ := by
  induction j using Nat.strong_induction_on with
  | _ j ih =>
    match j with
    | 0 => exact continuousAt_const
    | 1 =>
      simp only [echoA_one]
      exact continuousAt_id.div (continuousAt_id.sub continuousAt_const) (by show N₀ - 1 ≠ 0; intro h; linarith)
    | j + 2 =>
      have e : (fun N => echoA n N (j + 2)) = fun N => stepA n N (echoA n N) (j + 2) :=
        funext fun N => echoA_eq_step n N (j + 1)
      rw [e]
      simp only [stepA]
      refine ContinuousAt.div ?_ (continuousAt_const.mul (continuousAt_id.sub continuousAt_const)) ?_
      · exact Rj_cont (a := fun i N => echoA n N i) (by omega) (fun i hi => ih i (by omega))
      · have := hint (j + 2)
        show 2 * (N₀ - ((j + 2 : ℕ) : ℝ)) ≠ 0
        intro h; apply this; linarith

theorem wrong_slow_unif {n N₀ : ℝ} (hN1 : 1 < N₀) (hint : ∀ k : ℕ, N₀ ≠ k) :
    ∃ c ρm Bm : ℝ, 0 < c ∧ 0 < ρm ∧ ∃ t : Set ℝ, IsOpen t ∧ N₀ ∈ t ∧
      (∀ N ∈ t, 1 < N ∧ (∀ j : ℕ, 2 ≤ j → c * j ≤ |N - j|) ∧ 2 * slowRho n N c < ρm ∧ slowB N < Bm ∧ ∀ k : ℕ, N ≠ k) ∧
      ∀ w : ℝ, 0 < w → w < ρm → ContinuousAt (fun N => ev (ser (echoA n N)) w) N₀ := by
  obtain ⟨c₀, hc₀, hgap⟩ := exists_gap hN1 hint
  set c : ℝ := c₀ / 2 with hc
  have hc0 : 0 < c := by positivity
  have hρ0 : 0 < slowRho n N₀ c := slowRho_pos hc0 hN1
  have hρc : ContinuousAt (fun N => slowRho n N c) N₀ := by
    unfold slowRho slowB kap
    have hB : ContinuousAt (fun N : ℝ => 2 * (N / (N - 1))) N₀ :=
      continuousAt_const.mul (continuousAt_id.div (continuousAt_id.sub continuousAt_const) (by show N₀ - 1 ≠ 0; intro h; linarith))
    refine continuousAt_const.div ?_ ?_
    · refine (continuousAt_const.add continuousAt_id).add ?_
      refine ContinuousAt.mul ?_ ((continuousAt_const.add hB).pow 2)
      exact (((continuousAt_const.mul continuousAt_id).div_const n).sub continuousAt_const).abs
    · have := slowB_pos hN1
      have h : 0 < (1 + N₀) + |kap n N₀| * (1 + slowB N₀) ^ 2 := by positivity
      exact h.ne'
  have hBc : ContinuousAt slowB N₀ := by
    unfold slowB
    exact continuousAt_const.mul (continuousAt_id.div (continuousAt_id.sub continuousAt_const) (by show N₀ - 1 ≠ 0; intro h; linarith))
  have e1 : ∀ᶠ N in 𝓝 N₀, 1 < N := lt_mem_nhds hN1
  have e2 : ∀ᶠ N in 𝓝 N₀, |N - N₀| < c₀ := by
    have : ContinuousAt (fun N : ℝ => |N - N₀|) N₀ := (continuousAt_id.sub continuousAt_const).abs
    exact this.eventually (gt_mem_nhds (by simp [hc₀]))
  have e3 : ∀ᶠ N in 𝓝 N₀, slowRho n N₀ c / 2 < slowRho n N c := hρc.eventually (lt_mem_nhds (by linarith))
  have e4 : ∀ᶠ N in 𝓝 N₀, slowB N < slowB N₀ + 1 := hBc.eventually (gt_mem_nhds (by linarith))
  have e5 : ∀ᶠ N : ℝ in 𝓝 N₀, 1 < N ∧ (∀ j : ℕ, 2 ≤ j → c * j ≤ |N - j|) ∧ slowRho n N₀ c / 2 < slowRho n N c ∧
      slowB N < slowB N₀ + 1 ∧ ∀ k : ℕ, N ≠ k := by
    filter_upwards [e1, e2, e3, e4] with N h1 h2 h3 h4
    have hgapN : ∀ j : ℕ, 2 ≤ j → c * j ≤ |N - j| := by
      intro j hj
      have hj' : (2 : ℝ) ≤ j := by exact_mod_cast hj
      have := hgap j
      have h5 : |N₀ - j| ≤ |N₀ - N| + |N - j| := abs_sub_le N₀ N j
      rw [abs_sub_comm N₀ N] at h5
      rw [hc]; nlinarith
    refine ⟨h1, hgapN, h3, h4, fun k hk => ?_⟩
    rcases Nat.lt_or_ge k 2 with hk2 | hk2
    · have : (k : ℝ) ≤ 1 := by exact_mod_cast Nat.lt_succ_iff.mp hk2
      linarith
    · have := hgapN k hk2
      have hk0 : (2 : ℝ) ≤ k := by exact_mod_cast hk2
      rw [hk, sub_self, abs_zero] at this
      nlinarith
  obtain ⟨t, ht, hto, ht0⟩ := eventually_nhds_iff.mp e5
  refine ⟨c, slowRho n N₀ c / 2, slowB N₀ + 1, hc0, by positivity, t, hto, ht0, fun N hN => ?_, ?_⟩
  · obtain ⟨a1, a2, a3, a4, a5⟩ := ht N hN
    exact ⟨a1, a2, a3, a4, a5⟩
  · intro w hw hwρ
    have hρm0 : 0 < slowRho n N₀ c / 2 := by positivity
    have hq : w / (slowRho n N₀ c / 2) < 1 := (div_lt_one hρm0).2 hwρ
    have hq0 : 0 ≤ w / (slowRho n N₀ c / 2) := by positivity
    have hsum : Summable fun j : ℕ => (slowB N₀ + 1) * c * (w / (slowRho n N₀ c / 2)) ^ j :=
      (summable_geometric_of_lt_one hq0 hq).mul_left _
    have hcont : ContinuousOn (fun N => ∑' j, coeff j (ser (echoA n N)) * w ^ j) t := by
      refine continuousOn_tsum (u := fun j => (slowB N₀ + 1) * c * (w / (slowRho n N₀ c / 2)) ^ j) (fun j => ?_) hsum
        (fun j N hN => ?_)
      · intro N hN
        obtain ⟨a1, -, -, -, a5⟩ := ht N hN
        simp only [coeff_ser_eq]
        exact ((echoA_cont (n := n) a1 a5 j).mul continuousAt_const).continuousWithinAt
      · obtain ⟨a1, a2, a3, a4, a5⟩ := ht N hN
        have hρN := slowRho_pos (n := n) hc0 a1
        have hb := slow_bound (n := n) hc0 a1 a2 j
        have hsingle : |echoA n N j| * slowRho n N c ^ j ≤ slowB N * slowRho n N c := by
          refine le_trans ?_ (hb)
          exact Finset.single_le_sum (f := fun l => |echoA n N l| * slowRho n N c ^ l) (fun l _ => by positivity)
            (Finset.mem_range.mpr (by omega))
        have hρle : slowRho n N c ≤ c := by
          have := slowRho_mul (n := n) hc0 a1
          have hD : 1 ≤ (1 + N) + |kap n N| * (1 + slowB N) ^ 2 := by
            have : 0 ≤ |kap n N| * (1 + slowB N) ^ 2 := by positivity
            linarith
          nlinarith
        rw [Real.norm_eq_abs, coeff_ser_eq, abs_mul, abs_pow, abs_of_pos hw]
        have hw' : w ^ j = (w / slowRho n N c) ^ j * slowRho n N c ^ j := by
          rw [← mul_pow]; field_simp
        have hratio : w / slowRho n N c ≤ w / (slowRho n N₀ c / 2) :=
          div_le_div_of_nonneg_left hw.le hρm0 a3.le
        have hB : slowB N ≤ slowB N₀ + 1 := a4.le
        calc |echoA n N j| * w ^ j = (|echoA n N j| * slowRho n N c ^ j) * (w / slowRho n N c) ^ j := by
              rw [hw']; ring
          _ ≤ (slowB N * slowRho n N c) * (w / (slowRho n N₀ c / 2)) ^ j := by
              have := (slowB_pos a1).le
              have hpos : 0 ≤ slowB N * slowRho n N c := by positivity
              exact mul_le_mul hsingle (pow_le_pow_left₀ (by positivity) hratio j) (by positivity) hpos
          _ ≤ ((slowB N₀ + 1) * c) * (w / (slowRho n N₀ c / 2)) ^ j := by
              have := slowB_pos hN1
              refine mul_le_mul_of_nonneg_right (mul_le_mul hB hρle hρN.le (by linarith)) (by positivity)
    exact hcont.continuousAt (hto.mem_nhds ht0)

end

end DSS.EchoFreeSlowCont

