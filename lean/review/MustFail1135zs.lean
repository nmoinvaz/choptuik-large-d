import DSS

/-!
#1135: 28 mutated statements under the proof scripts of the true ones in `DSS/Proposition3Orders.lean` (sections 4–5:
every order on the strip, and the free wave; the controls are not copied; FORMAL.md row 7). This file must NOT compile.
From `lean/`:

    lake env lean review/MustFail1135zs.lean      -- exit 1, with 34 errors (a script can fail at several steps)

It shows that those proof scripts do not close a false goal. Each mutated statement is false at the point its
docstring names. Made by the scratch script `mkmustfail1135zr.py`, which copies each true theorem and changes only its
statement (and the last step of `wrong_wave_solves`, as its docstring says).
-/

namespace DSS.Proposition3Orders

open PowerSeries Set Filter Topology
open DSS.Proposition3 DSS.Proposition3Cons

noncomputable section

/-- closed in place of open: false, since (1/(k + 1), 0) lies in the strip and tends to (0, 0), which does not. -/
theorem wrong_isOpen_strip : IsClosed strip := isOpen_Ioo.prod isOpen_univ

/-- the closed interval in place of the open one: false at x = 0. -/
theorem wrong_mem_strip {x : ℝ} (θ : ℝ) (hx : x ∈ Icc (0 : ℝ) 1) : (x, θ) ∈ strip := mk_mem_prod hx (mem_univ θ)

/-- i < k − 1 in place of i < k: false at k = 1 and f = 1, where the hypothesis is empty and X does not divide the
series 1/(1 − X). -/
theorem wrong_dvd_mk {f : ℕ → ℝ} {k : ℕ} (h : ∀ i < k - 1, f i = 0) : (X : ℝ⟦X⟧) ^ k ∣ mk f :=
  X_pow_dvd_iff.2 fun i hi => by rw [coeff_mk]; exact h i hi

/-- f vanishing only for x < 1/2: false at f(x, θ) = max(x − 1/2, 0)², q = (3/4, 0), where ∂ₓf = 1/2 (check_orders.py,
part 5). -/
theorem wrong_dxt_zero {f : ℝ × ℝ → ℝ} (hf : ∀ q ∈ strip, q.1 < 1 / 2 → f q = 0) {q : ℝ × ℝ} (hq : q ∈ strip) :
    dx f q = 0 ∧ dθ f q = 0 := by
  have e : f =ᶠ[𝓝 q] fun _ => (0 : ℝ) := Filter.eventually_of_mem (isOpen_strip.mem_nhds hq) hf
  simp [dx, dθ, e.fderiv_eq]

/-- f vanishing at one point in place of on the strip: false at k = 1, fᵢ(x, θ) = x − 1/2 for every i, q = (1/2, 0),
where every coefficient of the series of ∂ₓf is 1. -/
theorem wrong_dvd_ser {f : ℕ → ℝ × ℝ → ℝ} {k : ℕ} (h : ∀ i < k, f i (1 / 2, 0) = 0) {q : ℝ × ℝ}
    (hq : q ∈ strip) : X ^ k ∣ ser f q ∧ X ^ k ∣ serx f q ∧ X ^ k ∣ sert f q :=
  ⟨dvd_mk fun i hi => h i hi q hq, dvd_mk fun i hi => (dxt_zero (h i hi) hq).1,
    dvd_mk fun i hi => (dxt_zero (h i hi) hq).2⟩

/-- 1 + x² in place of 1 − x²: false at x = 1/2, 4/3 against 4/5 (check_orders.py, part 5). -/
theorem wrong_xdP {x : ℝ} (hx : x ∈ Ioo (0 : ℝ) 1) : x * dP x = 1 / (1 + x ^ 2) := by
  have h1 : (1 : ℝ) - x ^ 2 ≠ 0 := by nlinarith [hx.1, hx.2]
  have h2 : x ≠ 0 := hx.1.ne'
  unfold dP
  field_simp

/-- the closed interval in place of the open one: false at x = 0. -/
theorem wrong_xdP_ne {x : ℝ} (hx : x ∈ Icc (0 : ℝ) 1) : x * dP x ≠ 0 := by
  have h1 : 0 < 1 - x ^ 2 := by nlinarith [hx.1, hx.2]
  rw [xdP hx]
  exact (one_div_pos.2 h1).ne'

/-- 2 − xΦ′ in place of 1 − xΦ′: false at x = 1/√2, where xΦ′ = 1/(1 − x²) = 2 (check_orders.py, part 5). -/
theorem wrong_one_sub_xdP {x : ℝ} (hx : x ∈ Ioo (0 : ℝ) 1) : 2 - x * dP x ≠ 0 := by
  have h1 : 0 < 1 - x ^ 2 := by nlinarith [hx.1, hx.2]
  have h2 : 1 < 1 / (1 - x ^ 2) := by
    rw [lt_div_iff₀ h1]
    nlinarith [hx.1]
  rw [xdP hx]
  exact ne_of_lt (by linarith)

/-- 1 + x² in place of 1 − x²: false at x = 1/2, 5/3 against 1 (check_orders.py, part 5). -/
theorem wrong_dP_mul {x : ℝ} (hx : x ∈ Ioo (0 : ℝ) 1) : x * (1 + x ^ 2) * dP x = 1 := by
  have h1 : (1 : ℝ) - x ^ 2 ≠ 0 := by nlinarith [hx.1, hx.2]
  exact mul_one_div_cancel (mul_ne_zero hx.1.ne' h1)

/-- U_k = 0 added to the conclusion: false at the free wave of `wave_solves` at order 0 with `bg0`: F = 0, ω = 0, p = m
= 0, b = c = 1, U₀ = x/(1 − x), V₀ = x/(1 + x), every other term 0, j₀ = 0, q = (1/2, 0), k = 0, where U₀ = 1
(check_orders.py, part 5). -/
theorem wrong_bc_vanish {F : ℝ → ℝ} {w : ℝ} {p px m mx b c : ℝ × ℝ → ℝ⟦X⟧} {U V B C : ℕ → ℝ × ℝ → ℝ}
    (hB : Background F p m b c) (hS : Solves w p px m mx b c U V B C) {j₀ : ℕ}
    (h0 : ∀ i < j₀, ∀ q ∈ strip, U i q = 0 ∧ V i q = 0) :
    ∀ k ≤ j₀ + 2, ∀ q ∈ strip, B k q = 0 ∧ C k q = 0 ∧ U k q = 0 := by
  intro k
  induction k using Nat.strong_induction_on with
  | _ k ih =>
    intro hk q hq
    obtain ⟨hbe, hbex, -⟩ := dvd_ser (fun i hi q hq => (ih i hi (by omega) q hq).1) hq
    obtain ⟨hga, hgax, -⟩ := dvd_ser (fun i hi q hq => (ih i hi (by omega) q hq).2) hq
    obtain ⟨hu, -, -⟩ := dvd_ser (fun i hi q hq => (h0 i hi q hq).1) hq
    obtain ⟨hv, -, -⟩ := dvd_ser (fun i hi q hq => (h0 i hi q hq).2) hq
    obtain ⟨e1, e2, -, -⟩ := hS q hq
    have hx : q.1 ∈ Ioo (0 : ℝ) 1 := hq.1
    have c2 := coeffS2 (by omega : k < j₀ + 3) q.1 (dP q.1) _ _ _ _ _ _ _ (hB.p q hq) (hB.m q hq) (hB.b q hq) hu hv
      hbe hbex
    have c1 := coeffS1 q.1 (dP q.1) _ _ _ _ _ (hB.b q hq) (hB.c0 q hq) hbe hga hgax
    rw [e2, map_zero] at c2
    rw [e1, map_zero] at c1
    simp only [ser, coeff_mk] at c1 c2
    have hb0 : B k q = 0 := (mul_eq_zero.1 c2.symm).resolve_left (one_sub_xdP hx)
    refine ⟨hb0, ?_⟩
    have : q.1 * dP q.1 * C k q = 0 := by rw [hb0] at c1; linarith
    exact (mul_eq_zero.1 this).resolve_left (xdP_ne hx)

/-- U_{j₀} = 0 added to the conclusion: false at the free wave of `wave_solves` at order 0 with `bg0`: F = 0, ω = 0, p =
m = 0, b = c = 1, U₀ = x/(1 − x), V₀ = x/(1 + x), every other term 0, j₀ = 0, q = (1/2, 0), where U₀ = 1
(check_orders.py, part 5). -/
theorem wrong_orders_vanish {F : ℝ → ℝ} {w : ℝ} {p px m mx b c : ℝ × ℝ → ℝ⟦X⟧} {U V B C : ℕ → ℝ × ℝ → ℝ}
    (hB : Background F p m b c) (hS : Solves w p px m mx b c U V B C) {j₀ : ℕ}
    (h0 : ∀ i < j₀, ∀ q ∈ strip, U i q = 0 ∧ V i q = 0) {q : ℝ × ℝ} (hq : q ∈ strip) :
    T30 (jetq F w j₀ U V q) = 0 ∧ T31 (jetq F w j₀ U V q) = 0 ∧ T40 (jetq F w j₀ U V q) = 0 ∧
      T41 (jetq F w j₀ U V q) = 0 ∧ U j₀ q = 0 := by
  have hBC := bc_vanish hB hS h0
  obtain ⟨hu, hux, hut⟩ := dvd_ser (fun i hi q hq => (h0 i hi q hq).1) hq
  obtain ⟨hv, hvx, hvt⟩ := dvd_ser (fun i hi q hq => (h0 i hi q hq).2) hq
  obtain ⟨hbe, -, -⟩ := dvd_ser (k := j₀ + 3) (fun i hi q hq => (hBC i (by omega) q hq).1) hq
  obtain ⟨hga, -, -⟩ := dvd_ser (k := j₀ + 3) (fun i hi q hq => (hBC i (by omega) q hq).2) hq
  obtain ⟨-, -, e3, e4⟩ := hS q hq
  have s3 := coeffS3 q.1 w (dP q.1) (F q.2 ^ 2 * (1 - q.1 ^ 2)) (p q) (px q) (m q) (b q) (c q) (ser U q) (serx U q)
    (sert U q) (ser V q) (serx V q) (sert V q) (ser B q) (ser C q) (hB.b q hq) (hB.c0 q hq) (hB.c1 q hq) (hB.c2 q hq)
    (hB.p q hq) (hB.m q hq) hu hux hut hv hbe hga
  have s4 := coeffS4 q.1 w (dP q.1) (F q.2 ^ 2 * (1 - q.1 ^ 2)) (p q) (m q) (mx q) (b q) (c q) (ser U q) (serx U q)
    (sert U q) (ser V q) (serx V q) (sert V q) (ser B q) (ser C q) (hB.b q hq) (hB.c0 q hq) (hB.c1 q hq) (hB.c2 q hq)
    (hB.p q hq) (hB.m q hq) hu hv hvx hvt hbe hga
  rw [e3] at s3
  rw [e4] at s4
  simp only [map_zero] at s3 s4
  exact ⟨s3.1.symm, s3.2.symm, s4.1.symm, s4.2.symm⟩

/-- V_{j₀} = U_{j₀} in place of U_{j₀}(1 − x)/(1 + x): false at the free wave of `wave_solves` at order 0 with `bg0`: F
= 0, ω = 0, p = m = 0, b = c = 1, U₀ = x/(1 − x), V₀ = x/(1 + x), every other term 0, j₀ = 0, q = (1/2, 0), 1/3 against
1 (check_orders.py, part 5). -/
theorem wrong_lowest {F : ℝ → ℝ} {w : ℝ} {p px m mx b c : ℝ × ℝ → ℝ⟦X⟧} {U V B C : ℕ → ℝ × ℝ → ℝ}
    (hB : Background F p m b c) (hS : Solves w p px m mx b c U V B C) {j₀ : ℕ}
    (h0 : ∀ i < j₀, ∀ q ∈ strip, U i q = 0 ∧ V i q = 0)
    (hA : ∀ x ∈ Ioo (0 : ℝ) 1, ∀ θ, DifferentiableAt ℝ (U j₀) (x, θ)) :
    (∀ q ∈ strip, V j₀ q = U j₀ q) ∧ TransportEq F w (U j₀) ∧
      ∀ k ≤ j₀ + 2, ∀ q ∈ strip, B k q = 0 ∧ C k q = 0 := by
  have hV : ∀ q ∈ strip, V j₀ q = Bof (U j₀) q := by
    intro q hq
    obtain ⟨h30, -, h40, -⟩ := orders_vanish hB hS h0 hq
    simp only [jetq, pjc, pj, T30, T40, ser, coeff_mk] at h30 h40
    exact (leading_B hq.1.1 (dP_mul hq.1)).1 ⟨h30, h40⟩
  refine ⟨hV, fun x hx θ => ?_, bc_vanish hB hS h0⟩
  have hq := mem_strip θ hx
  obtain ⟨-, h31, -, h41⟩ := orders_vanish hB hS h0 hq
  have hfj := fast_jet (F := F) (w := w) (T := pj 0 0 0 0 0 0 0 0 0 0 0 0) hx (hA x hx θ)
  have eV : V j₀ =ᶠ[𝓝 (x, θ)] Bof (U j₀) := Filter.eventually_of_mem (isOpen_strip.mem_nhds hq) hV
  have hFast : Fast (jetq F w j₀ U V (x, θ)) := by
    refine ⟨hx.1, hx.2, rfl, ?_, ?_, ?_⟩
    · simp only [jetq, pjc, pj, ser, coeff_mk]
      exact hV _ hq
    · have h := hfj.Bx
      simp only [jet] at h
      simp only [jetq, pjc, pj, ser, serx, coeff_mk]
      rw [show dx (V j₀) (x, θ) = dx (Bof (U j₀)) (x, θ) by simp only [dx, eV.fderiv_eq]]
      exact h
    · have h := hfj.Bt
      simp only [jet] at h
      simp only [jetq, pjc, pj, sert, coeff_mk]
      rw [show dθ (V j₀) (x, θ) = dθ (Bof (U j₀)) (x, θ) by simp only [dθ, eV.fderiv_eq]]
      exact h
  have hs := solv_identity hFast
  rw [h31, h41, show (jetq F w j₀ U V (x, θ)).x = x from rfl] at hs
  have e1 : (2 : ℝ) / (1 + x) ≠ 0 := div_ne_zero two_ne_zero (by linarith [hx.1])
  have hd : defect (jetq F w j₀ U V (x, θ)) = 0 := by
    have : -(2 / (1 + x)) * defect (jetq F w j₀ U V (x, θ)) = 0 := by rw [← hs]; ring
    exact (mul_eq_zero.1 this).resolve_left (neg_ne_zero.2 e1)
  have ht := (transport_F (J := jetq F w j₀ U V (x, θ)) (F := F θ) hx.1 hx.2 rfl).1
    ((transport_iff_defect _).2 hd)
  simp only [jetq, pjc, pj, ser, serx, sert, coeff_mk] at ht
  exact ht

/-- 2 ≤ n in place of 2 < n: false at n = 2 by `control_n2` (the free wave at order 0, whose fast mode is 2)
(check_orders.py, part 5). -/
theorem wrong_no_fast_mode {F : ℝ → ℝ} (hF : Continuous F) (w : ℝ) {n : ℝ} (hn : 2 ≤ n)
    {p px m mx b c : ℝ × ℝ → ℝ⟦X⟧} {U V B C : ℕ → ℝ × ℝ → ℝ}
    (hB : Background F p m b c) (hS : Solves w p px m mx b c U V B C)
    (hA : ∀ j, ∀ x ∈ Ioo (0 : ℝ) 1, ∀ θ, DifferentiableAt ℝ (U j) (x, θ))
    (hb : ∀ j θ0, ∃ K δ : ℝ, 0 < δ ∧ ∀ x ∈ Ioo (0 : ℝ) δ,
      |Real.exp (-n * Phi x) * (U j (x, chr w θ0 x) - V j (x, chr w θ0 x))| ≤ K) :
    ∀ j, ∀ q ∈ strip, U j q = 0 ∧ V j q = 0 ∧ B j q = 0 ∧ C j q = 0 := by
  have hUV : ∀ j, ∀ q ∈ strip, U j q = 0 ∧ V j q = 0 := by
    intro j
    induction j using Nat.strong_induction_on with
    | _ j ih =>
      obtain ⟨hV, hT, -⟩ := lowest hB hS ih (hA j)
      have hU0 : ∀ x ∈ Ioo (0 : ℝ) 1, ∀ θ, U j (x, θ) = 0 := by
        refine consequence_iii hF w hn (hA j) hT fun θ0 => ?_
        obtain ⟨K, δ, hδ, hK⟩ := hb j θ0
        refine ⟨K, min δ 1, lt_min hδ one_pos, fun x hx => ?_⟩
        have hx1 : x ∈ Ioo (0 : ℝ) 1 := ⟨hx.1, lt_of_lt_of_le hx.2 (min_le_right _ _)⟩
        have h := hK x ⟨hx.1, lt_of_lt_of_le hx.2 (min_le_left _ _)⟩
        rw [hV _ (mem_strip _ hx1)] at h
        exact h
      intro q hq
      have hu : U j q = 0 := hU0 q.1 hq.1 q.2
      refine ⟨hu, ?_⟩
      rw [hV q hq, Bof, hu, zero_mul, zero_div]
  intro j q hq
  obtain ⟨hu, hv⟩ := hUV j q hq
  exact ⟨hu, hv, bc_vanish hB hS (j₀ := j) (fun i _ q hq => hUV i q hq) j (by omega) q hq⟩

/-- j ≠ k₀ + 1 in place of j ≠ k₀: false at j = k₀ = 0, f = 1. -/
theorem wrong_wave_off {k0 j : ℕ} (h : j ≠ k0 + 1) (f : ℝ × ℝ → ℝ) (q : ℝ × ℝ) : wave k0 f j q = 0 := by
  simp [wave, h]

/-- X^(k+1) in place of X^k: false at k = 0, a = 1, 1 against X. -/
theorem wrong_mono_eq (k : ℕ) (a : ℝ) : monomial k a = X ^ (k + 1) * C a := by
  rw [X_pow_eq, ← monomial_zero_eq_C_apply, monomial_mul_monomial, add_zero, one_mul]

/-- order k₀ + 1 in place of k₀: false at k₀ = 0, f = 1, 1 against X. -/
theorem wrong_ser_wave (k0 : ℕ) (f : ℝ × ℝ → ℝ) (q : ℝ × ℝ) : ser (wave k0 f) q = monomial (k0 + 1) (f q) := by
  ext j
  simp only [ser, wave, coeff_mk, coeff_monomial]
  split_ifs <;> rfl

/-- f in place of ∂ₓf: false at f = `fU`, k₀ = 0, q = (1/2, 0), 4 against 1 (check_orders.py, part 5). -/
theorem wrong_serx_wave (k0 : ℕ) (f : ℝ × ℝ → ℝ) (q : ℝ × ℝ) : serx (wave k0 f) q = monomial k0 (f q) := by
  ext j
  simp only [serx, wave, coeff_mk, coeff_monomial]
  split_ifs
  · rfl
  · simp [dx]

/-- ∂ₓf in place of ∂_θf: false at f = `fU`, k₀ = 0, q = (1/2, 0), 0 against 4 (check_orders.py, part 5). -/
theorem wrong_sert_wave (k0 : ℕ) (f : ℝ × ℝ → ℝ) (q : ℝ × ℝ) : sert (wave k0 f) q = monomial k0 (dx f q) := by
  ext j
  simp only [sert, wave, coeff_mk, coeff_monomial]
  split_ifs
  · rfl
  · simp [dθ]

/-- the terms 1 in place of 0: false at every q, where the series is 1/(1 − X). -/
theorem wrong_ser_zero (q : ℝ × ℝ) : ser (fun _ _ => (1 : ℝ)) q = 0 ∧ serx (fun _ _ => (0 : ℝ)) q = 0 := by
  constructor <;> ext j <;> simp [ser, serx, dx]

/-- 0 < x < 2 in place of 0 < x < 1: false at x = 1, where x/(1 − x) is unbounded as x → 1⁻. -/
theorem wrong_fU_diff : ∀ x ∈ Ioo (0 : ℝ) 2, ∀ θ, DifferentiableAt ℝ fU (x, θ) := fun x hx θ => by
  have h1 : (1 : ℝ) - x ≠ 0 := by linarith [hx.2]
  unfold fU
  fun_prop (disch := exact h1)

/-- 1/(1 − x) in place of 1/(1 − x)²: false at q = (1/2, 0), 4 against 2 (check_orders.py, part 5). -/
theorem wrong_dx_fU {q : ℝ × ℝ} (hq : q.1 ∈ Ioo (0 : ℝ) 1) : dx fU q = 1 / (1 - q.1) := by
  obtain ⟨x, θ⟩ := q
  have hx : x ∈ Ioo (0 : ℝ) 1 := hq
  have h1 : (1 : ℝ) - x ≠ 0 := by linarith [hx.2]
  have h := (hasDerivAt_id x).div ((hasDerivAt_const x (1 : ℝ)).sub (hasDerivAt_id x)) h1
  rw [(hasDerivAt_dx (fU_diff x hx θ)).unique h]
  show (1 * (1 - x) - x * (0 - 1)) / (1 - x) ^ 2 = 1 / (1 - x) ^ 2
  congr 1
  ring

/-- 1/(1 + x) in place of 1/(1 + x)²: false at q = (1/2, 0), 4/9 against 2/3 (check_orders.py, part 5). -/
theorem wrong_dx_fV {q : ℝ × ℝ} (hq : q.1 ∈ Ioo (0 : ℝ) 1) : dx fV q = 1 / (1 + q.1) := by
  obtain ⟨x, θ⟩ := q
  have hx : x ∈ Ioo (0 : ℝ) 1 := hq
  have h1 : (1 : ℝ) + x ≠ 0 := by linarith [hx.1]
  have hd : DifferentiableAt ℝ fV (x, θ) := by
    unfold fV
    fun_prop (disch := exact h1)
  have h := (hasDerivAt_id x).div ((hasDerivAt_const x (1 : ℝ)).add (hasDerivAt_id x)) h1
  rw [(hasDerivAt_dx hd).unique h]
  show (1 * (1 + x) - x * (0 + 1)) / (1 + x) ^ 2 = 1 / (1 + x) ^ 2
  congr 1
  ring

/-- V = x/(1 − x) in place of x/(1 + x): false at x = 1/2, k₀ = 0, where order 0 of S3 is −1/3 (check_orders.py, part
5). -/
theorem wrong_wave_S3 {x : ℝ} (hx : x ∈ Ioo (0 : ℝ) 1) (k0 : ℕ) (at' : ℝ) :
    S3 X x 0 (dP x) 0 0 0 1 1 (monomial k0 (x / (1 - x))) (monomial k0 (1 / (1 - x) ^ 2)) (monomial k0 at')
      (monomial k0 (x / (1 - x))) 0 0 = 0 := by
  have h1 : (1 : ℝ) - x ≠ 0 := by linarith [hx.2]
  have h2 : (1 : ℝ) + x ≠ 0 := by linarith [hx.1]
  have h3 : x ≠ 0 := hx.1.ne'
  have h4 : (1 : ℝ) - x ^ 2 ≠ 0 := by nlinarith [hx.1, hx.2]
  have T0 : -x * (x - 1) * dP x * (x / (1 - x)) - 1 / 2 * (x / (1 - x) + x / (1 + x)) = 0 := by
    unfold dP
    field_simp
    ring
  have T2 : x * (x - 1) * (1 / (1 - x) ^ 2) + x / (1 - x) = 0 := by
    field_simp
    ring
  have sh := S3_shift X k0 x 0 (dP x) 0 0 0 1 1 (C (x / (1 - x))) (C (1 / (1 - x) ^ 2)) (C at') (C (x / (1 + x))) 0 0
  simp only [mul_zero] at sh
  simp only [mono_eq, sh]
  have key : S3 X x 0 (dP x) 0 0 0 1 1 (C (x / (1 - x))) (C (1 / (1 - x) ^ 2)) (C at') (C (x / (1 + x))) 0 0 =
      C (-x * (x - 1) * dP x * (x / (1 - x)) - 1 / 2 * (x / (1 - x) + x / (1 + x)))
        + X ^ 2 * C (x * (x - 1) * (1 / (1 - x) ^ 2) + x / (1 - x)) := by
    simp only [S3, algebraMap_eq, map_add, map_sub, map_mul, map_neg, map_one, map_zero, zero_mul]
    ring
  rw [key, T0, T2, map_zero, mul_zero, add_zero, mul_zero]

/-- ∂ₓV = 1/(1 − x)² in place of 1/(1 + x)²: false at x = 1/2, k₀ = 0, where order 2 of S4 is 8/3 (check_orders.py, part
5). -/
theorem wrong_wave_S4 {x : ℝ} (hx : x ∈ Ioo (0 : ℝ) 1) (k0 : ℕ) (vt' : ℝ) :
    S4 X x 0 (dP x) 0 0 0 1 1 (monomial k0 (x / (1 - x))) (monomial k0 (x / (1 + x)))
      (monomial k0 (1 / (1 - x) ^ 2)) (monomial k0 vt') 0 0 = 0 := by
  have h1 : (1 : ℝ) - x ≠ 0 := by linarith [hx.2]
  have h2 : (1 : ℝ) + x ≠ 0 := by linarith [hx.1]
  have h3 : x ≠ 0 := hx.1.ne'
  have h4 : (1 : ℝ) - x ^ 2 ≠ 0 := by nlinarith [hx.1, hx.2]
  have T0 : -x * (x + 1) * dP x * (x / (1 + x)) + 1 / 2 * (x / (1 - x) + x / (1 + x)) = 0 := by
    unfold dP
    field_simp
    ring
  have T2 : x * (x + 1) * (1 / (1 + x) ^ 2) - x / (1 + x) = 0 := by
    field_simp
    ring
  have sh := S4_shift X k0 x 0 (dP x) 0 0 0 1 1 (C (x / (1 - x))) (C (x / (1 + x))) (C (1 / (1 + x) ^ 2)) (C vt') 0 0
  simp only [mul_zero] at sh
  simp only [mono_eq, sh]
  have key : S4 X x 0 (dP x) 0 0 0 1 1 (C (x / (1 - x))) (C (x / (1 + x))) (C (1 / (1 + x) ^ 2)) (C vt') 0 0 =
      C (-x * (x + 1) * dP x * (x / (1 + x)) + 1 / 2 * (x / (1 - x) + x / (1 + x)))
        + X ^ 2 * C (x * (x + 1) * (1 / (1 + x) ^ 2) - x / (1 + x)) := by
    simp only [S4, algebraMap_eq, map_add, map_sub, map_mul, map_neg, map_one, map_zero, zero_mul]
    ring
  rw [key, T0, T2, map_zero, mul_zero, add_zero, mul_zero]

/-- U and V exchanged: false at k₀ = 0, q = (1/2, 0), where order 0 of S3 is −4/9 (check_orders.py, part 5). Its last
step matches `wave_S3` and `wave_S4` by `convert … using 2`, so that the mismatch is reported as unsolved goals rather
than as a heartbeat timeout of the unifier on real quotients. -/
theorem wrong_wave_solves (k0 : ℕ) :
    Solves 0 0 0 0 0 1 1 (wave k0 fV) (wave k0 fU) (fun _ _ => 0) (fun _ _ => 0) := by
  intro q hq
  have hx : q.1 ∈ Ioo (0 : ℝ) 1 := hq.1
  simp only [ser_wave, serx_wave, sert_wave, (ser_zero q).1, (ser_zero q).2, dx_fU hx, dx_fV hx]
  refine ⟨by simp [S1], by simp [S2], ?_, ?_⟩
  · convert wave_S3 hx k0 _ using 2
  · convert wave_S4 hx k0 _ using 2

/-- F = 1 in place of F = 0: false at q = (1/2, 0), where the coefficient 2 of c = 1 is 0 and not −(1 − 1/4)
(check_orders.py, part 5). -/
theorem wrong_bg0 : Background (fun _ => 1) 0 0 1 1 :=
  ⟨fun _ _ => dvd_zero _, fun _ _ => dvd_zero _, fun _ _ => by simp, fun _ _ => by simp, fun _ _ => by simp,
    fun _ _ => by simp⟩

/-- f continuous in place of differentiable: false at f(x, θ) = |x − 1/2|, k₀ = j = 0, x = 1/2. -/
theorem wrong_wave_diff (k0 : ℕ) {f : ℝ × ℝ → ℝ} (hf : ∀ x ∈ Ioo (0 : ℝ) 1, ∀ θ, ContinuousAt f (x, θ)) :
    ∀ j, ∀ x ∈ Ioo (0 : ℝ) 1, ∀ θ, DifferentiableAt ℝ (wave k0 f j) (x, θ) := by
  intro j x hx θ
  unfold wave
  split_ifs
  · exact hf x hx θ
  · exact differentiableAt_const 0

/-- e^(−3Φ) in place of e^(−2Φ): false at x = 1/2, where e^(−3Φ)(fU − fV) = 2√(1 − x²)/x = 2√3 (check_orders.py, part
5). -/
theorem wrong_free_fast {x : ℝ} (hx : x ∈ Ioo (0 : ℝ) 1) (θ : ℝ) :
    Real.exp (-3 * Phi x) * (fU (x, θ) - fV (x, θ)) = 2 := by
  have h0 := hx.1
  have h1 : (1 : ℝ) - x ≠ 0 := by linarith [hx.2]
  have h2 : (1 : ℝ) + x ≠ 0 := by linarith [hx.1]
  have h4 : (1 : ℝ) - x ^ 2 ≠ 0 := by nlinarith [hx.1, hx.2]
  rw [exp_nPhi h0 hx.2, show (2 : ℝ) / 2 = 1 by norm_num, Real.rpow_one, Real.rpow_neg h0.le, Real.rpow_two]
  simp only [fU, fV]
  field_simp
  ring

end

end DSS.Proposition3Orders
