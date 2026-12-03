import DSS

/-!
#1135: 24 mutated statements under the proof scripts of the true ones in `DSS/Proposition2Gauss.lean` (Euler's
transformation, the first coefficient of the connection formula and Gauss's sum; FORMAL.md row 5). This file must NOT
compile. From `lean/`:

    lake env lean review/MustFail1135ga.lean      -- exit 1, with 27 errors (a script can fail at several steps)

It shows that those proof scripts do not close a false goal. Each mutated statement is false at the point its docstring
names. Made by the scratch script `mkreview1135ga.py`, which copies each true theorem and changes only its statement;
the controls are not copied.
-/

namespace DSS.Proposition2

open Complex Set Filter Topology Finset

noncomputable section

/-- m + 1 in place of m: false at m = 0, u = 1, where z u(z) is 0 at 0, 0 against 1. -/
theorem wrong_idz_mul (m : ℕ) {u : ℂ → ℂ} (hu : ContDiffAt ℂ m u 0) :
    iteratedDeriv m (fun z => z * u z) 0 = (m + 1) * iteratedDeriv (m - 1) u 0 := by
  rw [iteratedDeriv_fun_mul (f := fun z : ℂ => z) (g := u) contDiffAt_id hu]
  simp only [iteratedDeriv_fun_id_zero]
  rcases m with _ | m
  · simp
  · rw [Finset.sum_eq_single 1]
    · simp
    · intro i _ hi; simp [hi]
    · intro h; simp at h

/-- 1 in place of 2: false at i = 2, where 2!/0! · 0⁰ = 2. -/
theorem wrong_two_desc (i : ℕ) : ((Nat.descFactorial 2 i : ℕ) : ℂ) * (0 : ℂ) ^ (2 - i) = if i = 2 then 1 else 0 := by
  rcases i with _ | _ | _ | i
  · simp
  · simp
  · simp
  · rw [Nat.descFactorial_eq_zero_iff_lt.2 (by omega)]; simp

/-- m² in place of m(m − 1): false at m = 1, u = 1, where z² has derivative 0 at 0, 0 against 1. -/
theorem wrong_sqz_mul (m : ℕ) {u : ℂ → ℂ} (hu : ContDiffAt ℂ m u 0) :
    iteratedDeriv m (fun z => z ^ 2 * u z) 0 = m * m * iteratedDeriv (m - 2) u 0 := by
  rw [iteratedDeriv_fun_mul (f := fun z : ℂ => z ^ 2) (g := u) (contDiffAt_id.pow 2) hu]
  simp only [iteratedDeriv_pow, two_desc]
  rcases m with _ | _ | m
  · simp
  · simp
  · rw [Finset.sum_eq_single 2]
    · simp only [Nat.cast_choose_two]
      push_cast
      ring
    · intro i _ hi; simp [hi]
    · intro h; simp at h

/-- c = 0 allowed: false at a = b = 1, c = 0, h(z) = z/(1 − z)², which solves Gauss's equation with h(0) = 0 and h(1/2)
= 2 (`check_gauss_mp.py --part=points`). -/
theorem wrong_gauss_unique {a b c : ℂ} (hc : ∀ m : ℕ, (m + 1 : ℂ) ≠ -c) {h : ℂ → ℂ}
    (hd : DifferentiableOn ℂ h (Metric.ball 0 1))
    (hode : ∀ z ∈ Metric.ball (0 : ℂ) 1, gaussOp a b c z (h z) (deriv h z) (deriv (deriv h) z) = 0)
    (h0 : h 0 = 0) {z : ℂ} (hz : z ∈ Metric.ball (0 : ℂ) 1) : h z = 0 := by
  have h0b : (0 : ℂ) ∈ Metric.ball (0 : ℂ) 1 := Metric.mem_ball_self one_pos
  have a0 : AnalyticAt ℂ h 0 := hd.analyticOnNhd Metric.isOpen_ball 0 h0b
  have a1 : AnalyticAt ℂ (deriv h) 0 := a0.deriv
  have a2 : AnalyticAt ℂ (deriv (deriv h)) 0 := a1.deriv
  have hrec : ∀ m : ℕ, ((m : ℂ) + c) * iteratedDeriv (m + 1) h 0 =
      ((m : ℂ) + a) * ((m : ℂ) + b) * iteratedDeriv m h 0 := by
    intro m
    set P1 : ℂ → ℂ := fun z => z * deriv (deriv h) z
    set P2 : ℂ → ℂ := fun z => z ^ 2 * deriv (deriv h) z
    set P3 : ℂ → ℂ := fun z => c * deriv h z
    set P4 : ℂ → ℂ := fun z => (a + b + 1) * (z * deriv h z)
    set P5 : ℂ → ℂ := fun z => a * b * h z
    have hE : P1 - P2 + P3 - P4 - P5 =ᶠ[𝓝 0] fun _ => (0 : ℂ) := by
      filter_upwards [Metric.isOpen_ball.mem_nhds h0b] with z hz
      have := hode z hz
      simp only [gaussOp] at this
      simp only [Pi.sub_apply, Pi.add_apply, P1, P2, P3, P4, P5]
      linear_combination this
    have hD := hE.iteratedDeriv_eq m
    rw [iteratedDeriv_fun_const_zero] at hD
    have c1 : ContDiffAt ℂ m P1 0 := (analyticAt_id.mul a2).contDiffAt
    have c2 : ContDiffAt ℂ m P2 0 := ((analyticAt_id.pow 2).mul a2).contDiffAt
    have c3 : ContDiffAt ℂ m P3 0 := (analyticAt_const.mul a1).contDiffAt
    have c4 : ContDiffAt ℂ m P4 0 := (analyticAt_const.mul (analyticAt_id.mul a1)).contDiffAt
    have c5 : ContDiffAt ℂ m P5 0 := (analyticAt_const.mul a0).contDiffAt
    rw [iteratedDeriv_sub (f := P1 - P2 + P3 - P4) (g := P5) (((c1.sub c2).add c3).sub c4) c5,
      iteratedDeriv_sub (f := P1 - P2 + P3) (g := P4) ((c1.sub c2).add c3) c4,
      iteratedDeriv_add (f := P1 - P2) (g := P3) (c1.sub c2) c3, iteratedDeriv_sub c1 c2] at hD
    have e1 : iteratedDeriv m P1 0 = m * iteratedDeriv (m - 1) (deriv (deriv h)) 0 :=
      idz_mul m a2.contDiffAt
    have e2 : iteratedDeriv m P2 0 = m * (m - 1) * iteratedDeriv (m - 2) (deriv (deriv h)) 0 :=
      sqz_mul m a2.contDiffAt
    have e3 : iteratedDeriv m P3 0 = c * iteratedDeriv m (deriv h) 0 := iteratedDeriv_const_mul_field _ _
    have e4 : iteratedDeriv m P4 0 = (a + b + 1) * (m * iteratedDeriv (m - 1) (deriv h) 0) := by
      rw [show P4 = fun z => (a + b + 1) * (fun z => z * deriv h z) z from rfl,
        iteratedDeriv_const_mul_field, idz_mul m a1.contDiffAt]
    have e5 : iteratedDeriv m P5 0 = a * b * iteratedDeriv m h 0 := iteratedDeriv_const_mul_field _ _
    rw [e1, e2, e3, e4, e5] at hD
    have s1 : iteratedDeriv m (deriv h) 0 = iteratedDeriv (m + 1) h 0 := by rw [iteratedDeriv_succ']
    rw [s1] at hD
    rcases m with _ | _ | m
    · push_cast at hD ⊢; linear_combination hD
    · have t1 : iteratedDeriv (0 + 1 - 1) (deriv (deriv h)) 0 = iteratedDeriv (0 + 1 + 1) h 0 := by
        rw [iteratedDeriv_succ', iteratedDeriv_succ']
      have t3 : iteratedDeriv (0 + 1 - 1) (deriv h) 0 = iteratedDeriv (0 + 1) h 0 := by
        rw [iteratedDeriv_succ']
      rw [t1, t3] at hD
      push_cast at hD ⊢
      linear_combination hD
    · have t1 : iteratedDeriv (m + 2 - 1) (deriv (deriv h)) 0 = iteratedDeriv (m + 2 + 1) h 0 := by
        rw [show m + 2 - 1 = m + 1 by omega, ← iteratedDeriv_succ', ← iteratedDeriv_succ']
      have t2 : iteratedDeriv (m + 2 - 2) (deriv (deriv h)) 0 = iteratedDeriv (m + 2) h 0 := by
        rw [show m + 2 - 2 = m by omega, ← iteratedDeriv_succ', ← iteratedDeriv_succ']
      have t3 : iteratedDeriv (m + 2 - 1) (deriv h) 0 = iteratedDeriv (m + 2) h 0 := by
        rw [show m + 2 - 1 = m + 1 by omega, ← iteratedDeriv_succ']
      rw [t1, t2, t3] at hD
      push_cast at hD ⊢
      linear_combination hD
  have hall : ∀ m : ℕ, iteratedDeriv m h 0 = 0 := by
    intro m
    induction m with
    | zero => simpa using h0
    | succ m ih =>
      have := hrec m
      rw [ih, mul_zero] at this
      have hmc : (m : ℂ) + c ≠ 0 := fun e => hc m (by linear_combination e)
      exact (mul_eq_zero.1 this).resolve_left hmc
  rw [← Complex.taylorSeries_eq_on_ball' hz hd]
  simp [hall]

/-- w − 1 in place of 1 − w: false at w = 0, −1. -/
theorem wrong_one_sub_slit {w : ℂ} (hw : ‖w‖ < 1) : w - 1 ∈ slitPlane :=
  mem_slitPlane_iff.2 (Or.inl (by simp only [sub_re, one_re]; linarith [re_le_norm w]))

/-- w in place of 1 − w: false at w = 0. -/
theorem wrong_one_sub_ne' {w : ℂ} (hw : ‖w‖ < 1) : w ≠ 0 := slitPlane_ne_zero (one_sub_slit hw)

/-- without the sign: false at s = 1, w = 0, where 1 − x has derivative −1. -/
theorem wrong_hasDerivAt_pw (s : ℂ) {w : ℂ} (hw : ‖w‖ < 1) :
    HasDerivAt (fun x : ℂ => (1 - x) ^ s) (s * (1 - w) ^ (s - 1)) w := by
  convert ((hasDerivAt_id' w).const_sub 1).cpow_const (c := s) (one_sub_slit hw) using 1; ring

/-- −eg1 in place of eg1: false at a = b = 1, c = 3, z = 0, where eg1 = −1 + 4/3 = 1/3 (`check_gauss_mp.py
--part=points`). -/
theorem wrong_hasDerivAt_eg {a b c : ℂ} (h : ND (c - a) (c - b) c) {z : ℂ} (hz : ‖z‖ < 1) :
    HasDerivAt (eg a b c) (-eg1 a b c z) z := by
  exact (hasDerivAt_pw (c - a - b) hz).mul (hasDerivAt_F h hz)

/-- + 1 on the derivative: false at every point, derivatives are unique. -/
theorem wrong_hasDerivAt_eg1 {a b c : ℂ} (h : ND (c - a) (c - b) c) {z : ℂ} (hz : ‖z‖ < 1) :
    HasDerivAt (eg1 a b c) (eg2 a b c z + 1) z := by
  have := (((hasDerivAt_pw (c - a - b - 1) hz).const_mul (-(c - a - b))).mul (hasDerivAt_F h hz)).add
    ((hasDerivAt_pw (c - a - b) hz).mul (hasDerivAt_dF h hz))
  convert this using 1
  · funext x; simp only [eg1, Pi.add_apply, Pi.mul_apply]
  · simp only [eg2, dF]; ring

/-- 1 in place of 0: false at every point of the disc, where the true statement makes the left side 0. -/
theorem wrong_gauss_eg {a b c : ℂ} (h : ND (c - a) (c - b) c) {z : ℂ} (hz : ‖z‖ < 1) :
    gaussOp a b c z (eg a b c z) (eg1 a b c z) (eg2 a b c z) = 1 := by
  have hG : gaussOp (c - a) (c - b) c z (₂F₁ (c - a) (c - b) c z) (dF (c - a) (c - b) c z)
      (ddF (c - a) (c - b) c z) = 0 := gauss_F h hz
  have hq := one_sub_ne' hz
  have e1 : (1 - z) ^ (c - a - b - 1) = (1 - z) ^ (c - a - b) / (1 - z) := by rw [cpow_sub _ _ hq, cpow_one]
  have e2 : (1 - z) ^ (c - a - b - 1 - 1) = (1 - z) ^ (c - a - b) / (1 - z) / (1 - z) := by
    rw [cpow_sub _ _ hq, cpow_one, e1]
  simp only [eg, eg1, eg2, gaussOp] at hG ⊢
  rw [e2, e1]
  generalize (1 - z) ^ (c - a - b) = P
  generalize ₂F₁ (c - a) (c - b) c z = u at hG ⊢
  generalize dF (c - a) (c - b) c z = u1 at hG ⊢
  generalize ddF (c - a) (c - b) c z = u2 at hG ⊢
  field_simp
  linear_combination P * (1 - z) * hG

/-- exponent a + b − c: false by `euler_control`, at a = b = 1, c = 3. -/
theorem wrong_euler {a b c : ℂ} (h : ND a b c) (h' : ND (c - a) (c - b) c) {z : ℂ} (hz : ‖z‖ < 1) :
    ₂F₁ a b c z = (1 - z) ^ (a + b - c) * ₂F₁ (c - a) (c - b) c z := by
  set H : ℂ → ℂ := fun w => ₂F₁ a b c w - eg a b c w with hH
  have mb : ∀ {w : ℂ}, w ∈ Metric.ball (0 : ℂ) 1 ↔ ‖w‖ < 1 := mem_ball_zero_iff
  have hD : ∀ {w : ℂ}, ‖w‖ < 1 → HasDerivAt H (dF a b c w - eg1 a b c w) w := fun hw =>
    (hasDerivAt_F h hw).sub (hasDerivAt_eg h' hw)
  have hD1 : ∀ {w : ℂ}, ‖w‖ < 1 → deriv H =ᶠ[𝓝 w] fun x => dF a b c x - eg1 a b c x := fun hw => by
    filter_upwards [Metric.isOpen_ball.mem_nhds (mb.2 hw)] with x hx
    exact (hD (mb.1 hx)).deriv
  have hD2 : ∀ {w : ℂ}, ‖w‖ < 1 → deriv (deriv H) w = ddF a b c w - eg2 a b c w := fun hw => by
    rw [(hD1 hw).deriv_eq]
    exact ((hasDerivAt_dF h hw).sub (hasDerivAt_eg1 h' hw)).deriv
  have hz0 := gauss_unique (a := a) (b := b) (c := c) (fun m => (h m).2.2) (h := H)
    (fun w hw => (hD (mb.1 hw)).differentiableAt.differentiableWithinAt)
    (fun w hw => by
      rw [(hD (mb.1 hw)).deriv, hD2 (mb.1 hw)]
      have e1 := gauss_F h (mb.1 hw)
      have e2 := gauss_eg (a := a) (b := b) h' (mb.1 hw)
      simp only [gaussOp, dF, ddF, eg, hH] at e1 e2 ⊢
      linear_combination e1 - e2)
    (by simp [hH, eg, ordinaryHypergeometric_zero]) (mb.2 hz)
  simp only [hH, eg] at hz0
  linear_combination hz0

/-- exponent c − a − b: false at a = b = 1, c = 3, where the derivatives at 0 are (c − a)(c − b)/c = 4/3 and −1 + ab/c =
−2/3. -/
theorem wrong_euler' {a b c : ℂ} (h : ND a b c) (h' : ND (c - a) (c - b) c) {z : ℂ} (hz : ‖z‖ < 1) :
    ₂F₁ (c - a) (c - b) c z = (1 - z) ^ (c - a - b) * ₂F₁ a b c z := by
  have e := euler (a := c - a) (b := c - b) (c := c) h' (by rw [sub_sub_cancel, sub_sub_cancel]; exact h) hz
  rw [show c - (c - a) - (c - b) = a + b - c by ring, sub_sub_cancel, sub_sub_cancel] at e
  exact e

/-- Γ(σ) in place of Γ(−σ): false by `connection_full_control`, at a = b = 1/2, c = 3/2. -/
theorem wrong_connection_full {a b c : ℂ} (h : ND a b c) (h' : ND (c - a) (c - b) c) (h1 : ND a b (a + b - c + 1))
    (h2 : ND (c - a) (c - b) (c - a - b + 1)) (h0 : a + b - c ≠ 0) :
    ∀ᶠ t : ℝ in 𝓝[<] 1, ₂F₁ a b c (t : ℂ) =
      Gamma c * Gamma (a + b - c) / (Gamma (c - a) * Gamma (c - b)) * ₂F₁ a b (a + b - c + 1) (1 - (t : ℂ)) +
      Gamma c * Gamma (a + b - c) / (Gamma a * Gamma b) *
        ((1 - (t : ℂ)) ^ (-(a + b - c)) * ₂F₁ (c - a) (c - b) (c - a - b + 1) (1 - (t : ℂ))) := by
  obtain ⟨A, hA⟩ := connection h h1 h2 h0
  set B := Gamma c * Gamma (a + b - c) / (Gamma a * Gamma b) with hB
  have e1 : c - a + (c - b) - c = c - a - b := by ring
  have h2' : ND (c - a) (c - b) (c - a + (c - b) - c + 1) := by rw [e1]; exact h2
  have h0' : c - a + (c - b) - c ≠ 0 := fun e => h0 (by linear_combination -e)
  have hF : (fun u : ℝ => ₂F₁ (c - a) (c - b) c (u : ℂ)) =ᶠ[𝓝[<] 1] fun u =>
      B * ₂F₁ (c - a) (c - b) (c - a - b + 1) (1 - (u : ℂ)) +
        A * ((1 - (u : ℂ)) ^ (-(c - a + (c - b) - c)) * ₂F₁ a b (a + b - c + 1) (1 - (u : ℂ))) := by
    filter_upwards [hA, Ioo_mem_nhdsLT (show (0 : ℝ) < 1 by norm_num)] with t ht ht'
    have hz : ‖(t : ℂ)‖ < 1 := by
      rw [norm_real, Real.norm_eq_abs, abs_of_pos ht'.1]; exact ht'.2
    have hq : 1 - (t : ℂ) ≠ 0 := one_sub_ne' hz
    have hP : (1 - (t : ℂ)) ^ (a + b - c) ≠ 0 := fun e => hq ((cpow_eq_zero_iff _ _).1 e).1
    rw [euler' h h' hz, ht, show -(c - a + (c - b) - c) = a + b - c by ring, cpow_neg]
    generalize (1 - (t : ℂ)) ^ (a + b - c) = P at hP ⊢
    field_simp
    ring
  have hAv := coeff_unique h' (not_pole_sigma h2' h0') (h₁ := fun u => B * ₂F₁ (c - a) (c - b) (c - a - b + 1)
    (1 - (u : ℂ))) (h₂ := fun u => ₂F₁ a b (a + b - c + 1) (1 - (u : ℂ)))
    (analyticAt_const.mul (analyticAt_F_one_sub h2)) (analyticAt_F_one_sub h1)
    (by simp [ordinaryHypergeometric_zero]) hF
  rw [e1] at hAv
  filter_upwards [hA] with t ht
  rw [ht, hAv]

/-- 1/k in place of 1/(k + 1): false at a = b = c = 1, k = 1, where T_2 = 1, 1 against 2. -/
theorem wrong_T_succ_seq {a b c : ℂ} (h : ND a b c) {k : ℕ} (hk : 0 < k) :
    T a b c (k + 1) = (k : ℂ) ^ (a + b - c) * (GammaSeq c k / (GammaSeq a k * GammaSeq b k)) / (k : ℂ) := by
  have hk0 : (k : ℂ) ≠ 0 := by exact_mod_cast hk.ne'
  have nk : ∀ x : ℂ, (k : ℂ) ^ x ≠ 0 := fun x e => hk0 ((cpow_eq_zero_iff _ _).1 e).1
  have hpow : (k : ℂ) ^ (a + b - c) = (k : ℂ) ^ a * (k : ℂ) ^ b / (k : ℂ) ^ c := by
    rw [cpow_sub _ _ hk0, cpow_add _ _ hk0]
  have hf : (k.factorial : ℂ) ≠ 0 := by exact_mod_cast k.factorial_ne_zero
  have hk1 : (k : ℂ) + 1 ≠ 0 := by exact_mod_cast k.succ_ne_zero
  have Pa := poch_ne_zero (fun j => (h j).1) (k + 1)
  have Pb := poch_ne_zero (fun j => (h j).2.1) (k + 1)
  have Pc := poch_ne_zero (fun j => (h j).2.2) (k + 1)
  simp only [T, ordinaryHypergeometricCoefficient, GammaSeq_eq, Nat.factorial_succ]
  rw [hpow]
  have := nk a; have := nk b; have := nk c
  push_cast
  field_simp

/-- Re(c − a − b) = 0 allowed: false at a = b = 1, c = 2, where T_k = 1/(k + 1). -/
theorem wrong_summable_T_one {a b c : ℂ} (h : ND a b c) (hσ : 0 ≤ (c - a - b).re) : Summable fun k => ‖T a b c k‖ := by
  have pole : ∀ {x : ℂ}, (∀ k : ℕ, (k : ℂ) ≠ -x) → ∀ k : ℕ, x ≠ -k :=
    fun hx k e => hx k (by rw [e]; ring)
  have hGa := Gamma_ne_zero (pole fun j => (h j).1)
  have hGb := Gamma_ne_zero (pole fun j => (h j).2.1)
  have hlim : Tendsto (fun k : ℕ => GammaSeq c k / (GammaSeq a k * GammaSeq b k)) atTop
      (𝓝 (Gamma c / (Gamma a * Gamma b))) :=
    (GammaSeq_tendsto_Gamma c).div ((GammaSeq_tendsto_Gamma a).mul (GammaSeq_tendsto_Gamma b)) (mul_ne_zero hGa hGb)
  set M := ‖Gamma c / (Gamma a * Gamma b)‖ + 1
  have hM : ∀ᶠ k : ℕ in atTop, ‖GammaSeq c k / (GammaSeq a k * GammaSeq b k)‖ < M :=
    hlim.norm.eventually (eventually_lt_nhds (lt_add_one _))
  have hre : (a + b - c).re = -(c - a - b).re := by rw [← neg_re]; ring_nf
  have hp : (a + b - c).re - 1 < -1 := by linarith
  have hg : Summable fun k : ℕ => M * (k : ℝ) ^ ((a + b - c).re - 1) := (Real.summable_nat_rpow.2 hp).mul_left M
  refine (summable_nat_add_iff 1).1 (Summable.of_norm_bounded_eventually hg ?_)
  rw [Nat.cofinite_eq_atTop]
  filter_upwards [hM, eventually_ge_atTop 1] with k hkM hk
  have hk' : 0 < k := hk
  have hkr : (0 : ℝ) < k := by exact_mod_cast hk'
  rw [norm_norm, T_succ_seq h hk', norm_div, norm_mul, norm_natCast_cpow_of_pos hk',
    show (k : ℂ) + 1 = ((k + 1 : ℕ) : ℂ) by push_cast; ring, Complex.norm_natCast, Real.rpow_sub_one hkr.ne']
  push_cast
  have hpos : 0 ≤ (k : ℝ) ^ (a + b - c).re := Real.rpow_nonneg hkr.le _
  calc (k : ℝ) ^ (a + b - c).re * ‖GammaSeq c k / (GammaSeq a k * GammaSeq b k)‖ / ((k : ℝ) + 1)
      ≤ (k : ℝ) ^ (a + b - c).re * M / k := by gcongr; linarith
    _ = M * ((k : ℝ) ^ (a + b - c).re / k) := by ring

/-- Γ(a + b − c) in place of Γ(c − a − b): false at a = b = 1/2, c = 3/2, where the sum is Γ(3/2)Γ(1/2) = π/2 and the
changed value Γ(3/2)Γ(−1/2) = −π (`check_gauss_mp.py --part=points`). -/
theorem wrong_gauss_sum {a b c : ℂ} (h : ND a b c) (h' : ND (c - a) (c - b) c) (hσ : 0 < (c - a - b).re)
    (hn : ∀ k : ℕ, c - a - b ≠ k + 1) :
    ₂F₁ a b c 1 = Gamma c * Gamma (a + b - c) / (Gamma (c - a) * Gamma (c - b)) := by
  have hS : Summable (T a b c) := (summable_T_one h hσ).of_norm
  have hAbel := Complex.tendsto_tsum_powerSeries_nhdsWithin_lt hS.hasSum.tendsto_sum_nat
  have hL : Tendsto (fun t : ℝ => ₂F₁ a b c (t : ℂ)) (𝓝[<] 1) (𝓝 (∑' n, T a b c n)) := by
    refine (hAbel.comp tendsto_map).congr fun t => ?_
    simp only [Function.comp, F_eq_tsum]
  have h1 : ND a b (a + b - c + 1) := fun k => ⟨(h k).1, (h k).2.1, fun e => hn k (by linear_combination -e)⟩
  have hz2 : 0 < (c - a - b + 1).re := by rw [add_re, one_re]; linarith
  have h2 : ND (c - a) (c - b) (c - a - b + 1) :=
    fun k => ⟨(h' k).1, (h' k).2.1, fun e => not_pole_of_re hz2 k (by rw [e, neg_neg])⟩
  have h0 : a + b - c ≠ 0 := fun e => by
    rw [show c - a - b = -(a + b - c) by ring, e, neg_zero, zero_re] at hσ
    exact lt_irrefl _ hσ
  have hR : Tendsto (fun t : ℝ =>
      Gamma c * Gamma (c - a - b) / (Gamma (c - a) * Gamma (c - b)) * ₂F₁ a b (a + b - c + 1) (1 - (t : ℂ)) +
      Gamma c * Gamma (a + b - c) / (Gamma a * Gamma b) *
        ((1 - (t : ℂ)) ^ (-(a + b - c)) * ₂F₁ (c - a) (c - b) (c - a - b + 1) (1 - (t : ℂ)))) (𝓝[<] 1)
      (𝓝 (Gamma c * Gamma (c - a - b) / (Gamma (c - a) * Gamma (c - b)) * 1 +
        Gamma c * Gamma (a + b - c) / (Gamma a * Gamma b) * 0)) := by
    refine (tendsto_const_nhds.mul ?_).add (tendsto_const_nhds.mul ?_)
    · have := ((analyticAt_F_one_sub h1).continuousAt.tendsto).mono_left (nhdsWithin_le_nhds (s := Iio 1))
      convert this using 2
      simp [ordinaryHypergeometric_zero]
    · exact tendsto_cpow_mul (by rw [show -(a + b - c) = c - a - b by ring]; exact hσ)
        (analyticAt_F_one_sub h2).continuousAt
  rw [mul_one, mul_zero, add_zero] at hR
  rw [F_eq_tsum]
  simp only [one_pow, mul_one]
  exact tendsto_nhds_unique hL (hR.congr' ((connection_full h h' h1 h2 h0).mono fun t ht => ht.symm))

/-- m in place of −m: false at x = 1, where y = 1 = m for m = 1 in every neighbourhood. -/
theorem wrong_eventually_not_pole {x : ℂ} (hx : ∀ m : ℕ, x ≠ -m) : ∀ᶠ y : ℂ in 𝓝 x, ∀ m : ℕ, y ≠ (m : ℂ) := by
  have h0 : (Gamma x)⁻¹ ≠ 0 := inv_ne_zero (Gamma_ne_zero hx)
  filter_upwards [differentiable_one_div_Gamma.continuous.continuousAt.eventually_ne h0] with y hy m e
  exact hy (by rw [e, Gamma_neg_nat_eq_zero, inv_zero])

/-- < in place of ≤: false at ε = 0. -/
theorem wrong_norm_le_cs (c : ℂ) {ε : ℝ} (hε : 0 ≤ ε) (j : ℕ) : ‖c + j‖ < ‖cs c ε + j‖ := by
  rw [← sq_le_sq₀ (norm_nonneg _) (norm_nonneg _), Complex.sq_norm, Complex.sq_norm, normSq_apply, normSq_apply]
  simp only [cs, add_re, add_im, natCast_re, natCast_im, mul_re, mul_im, ofReal_re, ofReal_im, I_re, I_im]
  unfold sgnIm; split_ifs with hc <;> nlinarith

/-- < in place of ≤: false at k = 0, where both sides are 1. -/
theorem wrong_poch_norm_le_cs (c : ℂ) {ε : ℝ} (hε : 0 ≤ ε) (k : ℕ) :
    ‖(ascPochhammer ℂ k).eval c‖ < ‖(ascPochhammer ℂ k).eval (cs c ε)‖ := by
  rw [poch_eq_prod, poch_eq_prod, norm_prod, norm_prod]
  exact Finset.prod_le_prod₀ (fun j _ => norm_nonneg _) (fun j _ => norm_le_cs c hε j)

/-- cs in place of −cs: false at c = 1, ε = 0, k = 1. -/
theorem wrong_nd_cs {a b c : ℂ} (h : ND a b c) {ε : ℝ} (hε : 0 ≤ ε) : ∀ k : ℕ, (k : ℂ) ≠ cs c ε := fun k e => by
  have h1 := norm_le_cs c hε k
  rw [show cs c ε + k = 0 by linear_combination e, norm_zero] at h1
  exact (h k).2.2 (by linear_combination norm_le_zero_iff.1 h1)

/-- < in place of ≤: false at k = 0, where both terms are 1. -/
theorem wrong_norm_T_cs {a b c : ℂ} (h : ND a b c) {ε : ℝ} (hε : 0 ≤ ε) (k : ℕ) : ‖T a b (cs c ε) k‖ < ‖T a b c k‖ := by
  have hp : 0 < ‖(ascPochhammer ℂ k).eval c‖ := norm_pos_iff.2 (poch_ne_zero (fun j => (h j).2.2) k)
  simp only [T, ordinaryHypergeometricCoefficient, norm_mul, norm_inv]
  gcongr
  exact poch_norm_le_cs c hε k

/-- Γ(c − a − b + 1) in place of Γ(c − a − b): false at a = b = 1, c = 4, n = 1, where the sum is Σ 6/((k + 1)(k + 2)(k
+ 3)) = 3/2 and the changed value 3!·2!/(2!·2!) = 3 (`check_gauss_mp.py --part=points`). -/
theorem wrong_gauss_sum_int {a b c : ℂ} (h : ND a b c) (h' : ND (c - a) (c - b) c) {n : ℕ} (hn : c - a - b = n + 1) :
    ₂F₁ a b c 1 = Gamma c * Gamma (c - a - b + 1) / (Gamma (c - a) * Gamma (c - b)) := by
  have pole : ∀ {x : ℂ}, (∀ k : ℕ, (k : ℂ) ≠ -x) → ∀ k : ℕ, x ≠ -k :=
    fun hx k e => hx k (by linear_combination e)
  have hσ : 0 < (c - a - b).re := by rw [hn]; simp; positivity
  have hc0 : Tendsto (cs c) (𝓝[>] (0 : ℝ)) (𝓝 c) := by
    have hct : Continuous (cs c) := by unfold cs; fun_prop
    have := (hct.tendsto 0).mono_left (nhdsWithin_le_nhds (s := Ioi 0))
    simpa [cs] using this
  have hL : Tendsto (fun ε : ℝ => ₂F₁ a b (cs c ε) (1 : ℂ)) (𝓝[>] 0) (𝓝 (₂F₁ a b c (1 : ℂ))) := by
    simp only [F_eq_tsum, one_pow, mul_one]
    refine tendsto_tsum_of_dominated_convergence (summable_T_one h hσ) (fun k => ?_) ?_
    · simp only [T, ordinaryHypergeometricCoefficient]
      exact tendsto_const_nhds.mul
        ((((Polynomial.continuous _).tendsto c).comp hc0).inv₀ (poch_ne_zero (fun j => (h j).2.2) k))
    · filter_upwards [self_mem_nhdsWithin] with ε (hε : 0 < ε) k
      exact norm_T_cs h hε.le k
  have pa : ∀ m : ℕ, c - a ≠ -m := pole fun j => (h' j).1
  have pb : ∀ m : ℕ, c - b ≠ -m := pole fun j => (h' j).2.1
  have pc : ∀ m : ℕ, c ≠ -m := pole fun j => (h j).2.2
  have ps : ∀ m : ℕ, c - a - b ≠ -m := not_pole_of_re hσ
  have hR : Tendsto (fun ε : ℝ => Gamma (cs c ε) * Gamma (cs c ε - a - b) / (Gamma (cs c ε - a) * Gamma (cs c ε - b)))
      (𝓝[>] 0) (𝓝 (Gamma c * Gamma (c - a - b) / (Gamma (c - a) * Gamma (c - b)))) :=
    (((continuousAt_Gamma _ pc).tendsto.comp hc0).mul
      ((continuousAt_Gamma _ ps).tendsto.comp ((hc0.sub_const a).sub_const b))).div
      (((continuousAt_Gamma _ pa).tendsto.comp (hc0.sub_const a)).mul
        ((continuousAt_Gamma _ pb).tendsto.comp (hc0.sub_const b)))
      (mul_ne_zero (Gamma_ne_zero pa) (Gamma_ne_zero pb))
  have hE : ∀ᶠ ε : ℝ in 𝓝[>] 0, ₂F₁ a b (cs c ε) 1 =
      Gamma (cs c ε) * Gamma (cs c ε - a - b) / (Gamma (cs c ε - a) * Gamma (cs c ε - b)) := by
    filter_upwards [self_mem_nhdsWithin, (hc0.sub_const a).eventually (eventually_not_pole pa),
      (hc0.sub_const b).eventually (eventually_not_pole pb)] with ε (hε : 0 < ε) ha hb
    have hre : (cs c ε - a - b).re = (c - a - b).re := by simp [cs]
    have him : (cs c ε - a - b).im = sgnIm c * ε := by
      have : (c - a - b).im = 0 := by rw [hn]; simp
      simp only [cs, sub_im, add_im, mul_im, ofReal_re, ofReal_im, I_re, I_im] at this ⊢
      linarith
    have hs0 : sgnIm c * ε ≠ 0 := mul_ne_zero (by unfold sgnIm; split_ifs <;> norm_num) hε.ne'
    refine gauss_sum (fun k => ⟨(h k).1, (h k).2.1, nd_cs h hε.le k⟩)
      (fun k => ⟨fun e => ha k (by linear_combination e), fun e => hb k (by linear_combination e),
        nd_cs h hε.le k⟩) (by rw [hre]; exact hσ) (fun k e => hs0 ?_)
    rw [← him, e]; simp
  exact tendsto_nhds_unique (hL.congr' hE) hR

/-- Γ(a)Γ(b) in place of Γ(c − a)Γ(c − b): false by `gauss_sum_control`, at a = 1, b = 2, c = 4. -/
theorem wrong_gauss_sum' {a b c : ℂ} (h : ND a b c) (h' : ND (c - a) (c - b) c) (hσ : 0 < (c - a - b).re) :
    ₂F₁ a b c 1 = Gamma c * Gamma (c - a - b) / (Gamma a * Gamma b) := by
  by_cases hn : ∃ n : ℕ, c - a - b = n + 1
  · obtain ⟨n, hn⟩ := hn; exact gauss_sum_int h h' hn
  · push Not at hn; exact gauss_sum h h' hσ hn

/-- g → 0 in place of g → 1: false at f = g = s = 0, A = 0, A' = 1. -/
theorem wrong_first_coeff_eq {f g s : ℝ → ℂ} {A A' : ℂ} (hg : Tendsto g (𝓝[<] 1) (𝓝 0))
    (h1 : ∀ᶠ t in 𝓝[<] 1, f t = A * g t + s t) (h2 : ∀ᶠ t in 𝓝[<] 1, f t = A' * g t + s t) : A = A' := by
  have e : ∀ᶠ t in 𝓝[<] 1, A * g t = A' * g t := by
    filter_upwards [h1, h2] with t e1 e2
    linear_combination e2 - e1
  simpa using tendsto_nhds_unique ((hg.const_mul A).congr' e) (hg.const_mul A')

end

end DSS.Proposition2
