import DSS

/-!
#1135: 18 mutated statements under the proof scripts of the true ones in `DSS/Proposition4Product.lean` (step (vi)'s
terms and bounds, eq:prop4 and the lemmas of its controls; FORMAL.md row 8). This file must NOT compile. From `lean/`:

    lake env lean review/MustFail1135pc.lean      -- exit 1, with 18 errors (a script can fail at several steps)

It shows that those proof scripts do not close a false goal. Each mutated statement is false at the point its docstring
names. Made by the scratch script `mkreview1135pa.py`, which copies each true theorem and changes only its statement;
the controls are not copied.
-/

open Complex Filter Topology Set Asymptotics

noncomputable section

namespace DSS.Proposition4Product

open DSS.Proposition4Binet (eval_trunc isBigO_cpow_nat pow_isBigO_pow wsum wsum_mul term_le_wsum wsum_nonneg)

open DSS.Proposition4 (tau Kc gfac)

/-- the ratio at k + 1: false at x = 1/2, s = i, ℓ = 0, k = 0, where T₀ ≠ 0 and ratio(s, 1)/ratio(s, 0) = αβ/(s + ½) =
(7 + i)/10 ≠ 1 (`check_stepv_mp.py --part=points`). -/
theorem wrong_T_identity {x : ℝ} (h0 : 0 < x) (h1 : x < 1) {l : ℤ} (hl : l = 0 ∨ l = -1) {s : ℂ} (hs : s.im ≠ 0)
    (k : ℕ) : K0 x s * Complex.Gamma ((k : ℂ) + (2 + s) / 2) * DarbouxH.term x s l k =
      T x s l k * Proposition4Rate.ratio s (k + 1) := by
  have hti := Proposition4.term_identity h0 h1 hl s (k : ℂ)
  have hα := Gamma_alpha_ne_zero hs
  have hβ := Gamma_beta_ne_zero hs
  have hγ := Gamma_gamma_ne_zero hs k
  have hf : (k.factorial : ℂ) ≠ 0 := by exact_mod_cast k.factorial_ne_zero
  have h1k : Complex.Gamma (1 + (k : ℂ)) = k.factorial := by rw [add_comm, Complex.Gamma_nat_eq_factorial]
  have hτ : (tau x l)⁻¹ ^ k = tau x l ^ (-(k : ℂ)) := by
    rw [Complex.cpow_neg, Complex.cpow_natCast, inv_pow]
  rw [DarbouxH.term, hτ, Proposition4Rate.ratio, Proposition4Rate.Fr, h1k, T, Lc, K0,
    show (k : ℂ) + (2 + s) / 2 = (2 + s) / 2 + k by ring]
  linear_combination (norm := skip) (Complex.Gamma ((2 + s) / 2 + k) * Complex.Gamma ((1 + s) / 2 + k) /
    (Complex.Gamma ((2 + s) / 2) * Complex.Gamma ((1 + s) / 2) * k.factorial)) * hti
  generalize Complex.Gamma (s + 1 / 2 + k) = G at hγ ⊢
  field_simp
  ring

/-- W⁻¹ in place of W: false at x = 1/2, s = i, k = 0, where T₀ ≠ 0 and W ≠ 1 (`weight_ne_one`; W = 0.0847 there,
`check_stepv_mp.py --part=points`). -/
theorem wrong_norm_T_neg_one (x : ℝ) (s : ℂ) (k : ℕ) :
    ‖T x s (-1) k‖ = Real.exp (2 * s.im * (Real.pi - (tau x (-1)).arg)) * ‖T x s 0 k‖ := by
  have hw := Proposition4.weight x s (k : ℂ) (by simp)
  simp only [T]
  rw [norm_mul (Kc s (-1) * tau x (-1) ^ (-((k : ℂ) + s + 1 / 2))),
    norm_mul (Kc s 0 * tau x 0 ^ (-((k : ℂ) + s + 1 / 2))), hw]
  ring

/-- Re s ≠ 0 in place of Im s ≠ 0: false at s = 1, where W = e⁰ = 1. -/
theorem wrong_weight_ne_one (x : ℝ) {s : ℂ} (hs : s.re ≠ 0) :
    Real.exp (-2 * s.im * (Real.pi - (tau x (-1)).arg)) ≠ 1 := by
  have hθ := (Proposition4.arg_tau_neg_one_mem x).2
  rw [Ne, Real.exp_eq_one_iff]
  exact mul_ne_zero (mul_ne_zero (by norm_num) hs) (sub_pos.2 hθ).ne'

/-- < in place of ≤: false at x = 1, s = i, where 0^{−1−i} = 0 in Lean makes both sides 0. -/
theorem wrong_norm_Mk_ge (x : ℝ) (s : ℂ) (k : ℕ) :
    |1 - Real.exp (-2 * s.im * (Real.pi - (tau x (-1)).arg))| * ‖T x s 0 k‖ < ‖Mk x s k‖ := by
  have h := abs_norm_sub_norm_le (T x s 0 k) (-T x s (-1) k)
  rw [norm_neg, sub_neg_eq_add, ← Mk_eq, norm_T_neg_one,
    show ‖T x s 0 k‖ - Real.exp (-2 * s.im * (Real.pi - (tau x (-1)).arg)) * ‖T x s 0 k‖ =
      (1 - Real.exp (-2 * s.im * (Real.pi - (tau x (-1)).arg))) * ‖T x s 0 k‖ by ring,
    abs_mul, abs_of_nonneg (norm_nonneg _)] at h
  exact h

/-- |τ₀|^{k+1} in place of |τ₀|^k: false at x = 1/2, s = i, k = 0, where T₀ ≠ 0 and |τ₀| = 1.664 (`check_stepv_mp.py
--part=points`). -/
theorem wrong_norm_T_zero (x : ℝ) (s : ℂ) (k : ℕ) :
    ‖T x s 0 k‖ = ‖Kc s 0 * tau x 0 ^ (-(s + 1 / 2)) * Lc x s‖ *
      (‖Complex.Gamma (s + 1 / 2 + k)‖ / ‖tau x 0‖ ^ (k + 1)) := by
  have hτ := Proposition4.tau_ne_zero x 0
  have hsplit : tau x 0 ^ (-((k : ℂ) + s + 1 / 2)) = tau x 0 ^ (-(s + 1 / 2)) * (tau x 0 ^ k)⁻¹ := by
    rw [show -((k : ℂ) + s + 1 / 2) = -(s + 1 / 2) + -(k : ℂ) by ring, Complex.cpow_add _ _ hτ]
    congr 1
    rw [Complex.cpow_neg, Complex.cpow_natCast]
  rw [T, hsplit]
  simp only [norm_mul, norm_inv, norm_pow]
  ring

/-- Re s + ½ in place of Re s − ½: false at s = 0, ρ = 1, k = 1, where the right side gains the factor (k + 1) = 2 and
Γ(3/2) ≠ 0. -/
theorem wrong_gamma_gfac (s : ℂ) {ρ : ℝ} (hρ : 0 < ρ) (k : ℕ) :
    ‖Complex.Gamma (s + 1 / 2 + k)‖ / ρ ^ k =
      ‖Proposition4.R (s - 3 / 2) (k + 1)‖ * gfac ρ (s.re + 1 / 2) k := by
  have hk : (0 : ℝ) < (k : ℝ) + 1 := by positivity
  have hre : (s - 3 / 2).re = s.re - 1 / 2 - 1 := by simp; ring
  rw [Proposition4.R, norm_div, norm_mul, Complex.norm_natCast_cpow_of_pos (Nat.succ_pos k), Complex.norm_natCast,
    gfac, show s - 3 / 2 + ((k + 1 : ℕ) : ℂ) + 1 = s + 1 / 2 + k by push_cast; ring, Nat.factorial_succ, hre]
  push_cast
  rw [Real.rpow_sub_one hk.ne']
  have hp : 0 < ((k : ℝ) + 1) ^ (s.re - 1 / 2) := Real.rpow_pos_of_pos hk _
  have hf : (0 : ℝ) < k.factorial := by exact_mod_cast k.factorial_pos
  field_simp

/-- 2 in place of ½: false at s = i, where it asks ‖R‖ = 2 eventually while R → 1 (`Proposition4.R_tendsto`). -/
theorem wrong_R_eventually {s : ℂ} (hs : s.im ≠ 0) :
    ∀ᶠ k : ℕ in atTop, 2 ≤ ‖Proposition4.R (s - 3 / 2) (k + 1)‖ ∧
      ‖Proposition4.R (s - 3 / 2) (k + 1)‖ ≤ 2 := by
  have h := ((Proposition4.R_tendsto (s - 3 / 2) (Proposition4.add_nat_ne_zero (by simpa using hs))).comp
    (tendsto_add_atTop_nat 1)).norm
  rw [norm_one] at h
  filter_upwards [h.eventually (Icc_mem_nhds (show (1 / 2 : ℝ) < 1 by norm_num) (show (1 : ℝ) < 2 by norm_num))]
    with k hk
  exact hk

/-- δ₁ in place of δ₀: false at x = 1/2, s = i, k = 0, δ₀ = 1, δ₁ = 0 and p with those coefficients, where the sides
differ by ratio(s, 0)T₀ ≠ 0. -/
theorem wrong_K0_acoef {x : ℝ} (h0 : 0 < x) (h1 : x < 1) {s : ℂ} (hs : s.im ≠ 0) {p : FormalMultilinearSeries ℂ ℂ ℂ}
    {δ₀ δ₁ : ℕ → ℂ} (hc : ∀ m, p.coeff m = DarbouxH.term x s 0 m * (1 + δ₀ m) +
      DarbouxH.term x s (-1) m * (1 + δ₁ m)) (k : ℕ) :
    K0 x s * acoef p s k =
      Proposition4Rate.ratio s k * (T x s 0 k * (1 + δ₁ k) + T x s (-1) k * (1 + δ₁ k)) := by
  have e0 := T_identity h0 h1 (Or.inl rfl) hs k
  have e1 := T_identity h0 h1 (Or.inr rfl) hs k
  rw [acoef, hc k]
  linear_combination (1 + δ₀ k) * e0 + (1 + δ₁ k) * e1

/-- range k in place of range (k + 1): false at x = 1/2, s = i, k = 0 and p the constant series 1, where y₀ = K₀c₀a₀ =
K₀Γ(β) ≠ 0 against the empty sum. -/
theorem wrong_ycoef_eq (x : ℝ) (s : ℂ) (p : FormalMultilinearSeries ℂ ℂ ℂ) (k : ℕ) :
    ycoef x s p k = K0 x s * ∑ j ∈ Finset.range k, ccoef ((2 + s) / 2) j * acoef p s (k - j) := by
  rw [ycoef, PowerSeries.coeff_mul, Finset.Nat.sum_antidiagonal_eq_sum_range_succ_mk]
  simp only [PowerSeries.coeff_mk]

/-- k < 1 allowed: false at k = 1/2, c = 1, r = 3, where ‖r − 1‖ = 2 ≤ 2 and ‖r‖ = 3 > 2. -/
theorem wrong_norm_le_one_add {r : ℂ} {k c : ℝ} (hk : 0 < k) (h : ‖r - 1‖ ≤ |c| / k) : ‖r‖ ≤ 1 + |c| := by
  have h1 : |c| / k ≤ |c| := div_le_self (abs_nonneg c) hk
  calc ‖r‖ = ‖(r - 1) + 1‖ := by rw [sub_add_cancel]
    _ ≤ ‖r - 1‖ + ‖(1 : ℂ)‖ := norm_add_le _ _
    _ ≤ 1 + |c| := by rw [norm_one]; linarith

/-- W in place of 1 + W: false at Ka = T0 = rt = k = 1 and T1 = d0 = d1 = cr = Cd = W = 0, where 1 ≤ 0 is asked. -/
theorem wrong_upper_at {Ka rt T0 T1 d0 d1 : ℂ} {k cr Cd W : ℝ} (hKa : Ka = rt * (T0 * (1 + d0) + T1 * (1 + d1)))
    (hk : 1 ≤ k) (hrt : ‖rt - 1‖ ≤ |cr| / k) (hd0 : ‖d0‖ ≤ |Cd| / k) (hd1 : ‖d1‖ ≤ |Cd| / k)
    (hT1 : ‖T1‖ = W * ‖T0‖) (hW : 0 ≤ W) : ‖Ka‖ ≤ (1 + |cr|) * (1 + |Cd|) * W * ‖T0‖ := by
  have hr := norm_le_one_add hk hrt
  have hd : ∀ d : ℂ, ‖d‖ ≤ |Cd| / k → ‖1 + d‖ ≤ 1 + |Cd| := fun d h => by
    calc ‖1 + d‖ ≤ ‖(1 : ℂ)‖ + ‖d‖ := norm_add_le _ _
      _ ≤ 1 + |Cd| := by rw [norm_one]; linarith [div_le_self (abs_nonneg Cd) hk]
  have a0 := hd _ hd0
  have a1 := hd _ hd1
  rw [hKa]
  calc ‖rt * (T0 * (1 + d0) + T1 * (1 + d1))‖ ≤ ‖rt‖ * (‖T0‖ * ‖1 + d0‖ + ‖T1‖ * ‖1 + d1‖) := by
        rw [norm_mul, ← norm_mul T0, ← norm_mul T1]; gcongr; exact norm_add_le _ _
    _ ≤ (1 + |cr|) * (‖T0‖ * (1 + |Cd|) + W * ‖T0‖ * (1 + |Cd|)) := by
        rw [hT1]; gcongr
    _ = (1 + |cr|) * (1 + |Cd|) * (1 + W) * ‖T0‖ := by ring

/-- without the factor 2: false at K0 = E = c0 = u = k = 1, g = 2, M = T0 = rt = 1, Sd = 2, Y = 3 and T1 = d0 = d1 = cr
= Cd = W = 0, where ‖Y − M‖ = 2 and the bound is 1. -/
theorem wrong_error_at {Y M T0 T1 Sd rt d0 d1 K0 : ℂ} {g k cr Cd W c0 u E : ℝ}
    (hdec : Y - M = K0 * Sd + (rt - 1) * M + rt * (T0 * d0 + T1 * d1)) (hk : 1 ≤ k)
    (hSd : ‖Sd‖ ≤ E * g / k) (hrt : ‖rt - 1‖ ≤ |cr| / k) (hd0 : ‖d0‖ ≤ |Cd| / k) (hd1 : ‖d1‖ ≤ |Cd| / k)
    (hT1 : ‖T1‖ = W * ‖T0‖) (hW : 0 ≤ W) (hu : 0 < u) (hM : u * ‖T0‖ ≤ ‖M‖) (hc0 : 0 < c0)
    (hg : c0 * g ≤ 2 * ‖T0‖) (hE : 0 ≤ E) :
    ‖Y - M‖ ≤ (‖K0‖ * E / (c0 * u) + |cr| + (1 + |cr|) * |Cd| * (1 + W) / u) * (‖M‖ / k) := by
  have hk0 : 0 < k := by linarith
  have hr := norm_le_one_add hk hrt
  have hT0M : ‖T0‖ ≤ ‖M‖ / u := by rw [le_div_iff₀ hu]; linarith
  have hgM : g ≤ 2 * ‖M‖ / (c0 * u) := by
    rw [le_div_iff₀ (mul_pos hc0 hu)]; nlinarith
  have h1 : ‖Y - M‖ ≤ ‖K0‖ * ‖Sd‖ + ‖rt - 1‖ * ‖M‖ + ‖rt‖ * (‖T0‖ * ‖d0‖ + ‖T1‖ * ‖d1‖) := by
    rw [hdec]
    refine (norm_add₃_le).trans ?_
    rw [norm_mul, norm_mul, norm_mul rt, ← norm_mul T0, ← norm_mul T1]
    gcongr
    exact norm_add_le _ _
  have e1 : ‖K0‖ * ‖Sd‖ ≤ 2 * ‖K0‖ * E / (c0 * u) * (‖M‖ / k) := by
    calc ‖K0‖ * ‖Sd‖ ≤ ‖K0‖ * (E * (2 * ‖M‖ / (c0 * u)) / k) := by
          gcongr; exact hSd.trans (by gcongr)
      _ = 2 * ‖K0‖ * E / (c0 * u) * (‖M‖ / k) := by ring
  have e2 : ‖rt - 1‖ * ‖M‖ ≤ |cr| * (‖M‖ / k) := by
    calc ‖rt - 1‖ * ‖M‖ ≤ |cr| / k * ‖M‖ := by gcongr
      _ = |cr| * (‖M‖ / k) := by ring
  have e3 : ‖rt‖ * (‖T0‖ * ‖d0‖ + ‖T1‖ * ‖d1‖) ≤ (1 + |cr|) * |Cd| * (1 + W) / u * (‖M‖ / k) := by
    calc ‖rt‖ * (‖T0‖ * ‖d0‖ + ‖T1‖ * ‖d1‖) ≤ (1 + |cr|) * (‖T0‖ * (|Cd| / k) + W * ‖T0‖ * (|Cd| / k)) := by
          rw [hT1]; gcongr
      _ = (1 + |cr|) * ((1 + W) * |Cd| / k * ‖T0‖) := by ring
      _ ≤ (1 + |cr|) * ((1 + W) * |Cd| / k * (‖M‖ / u)) := by gcongr
      _ = (1 + |cr|) * |Cd| * (1 + W) / u * (‖M‖ / k) := by ring
  have hsplit : (2 * ‖K0‖ * E / (c0 * u) + |cr| + (1 + |cr|) * |Cd| * (1 + W) / u) * (‖M‖ / k) =
      2 * ‖K0‖ * E / (c0 * u) * (‖M‖ / k) + |cr| * (‖M‖ / k) + (1 + |cr|) * |Cd| * (1 + W) / u * (‖M‖ / k) := by
    ring
  rw [hsplit]
  linarith

/-- ρ = 0 allowed: false at ρ = 0, k = 1, where 1! · 2^p/0 = 0 in Lean. -/
theorem wrong_gfac_pos {ρ : ℝ} (hρ : 0 ≤ ρ) (p : ℝ) (k : ℕ) : 0 < gfac ρ p k :=
  div_pos (mul_pos (Nat.cast_pos.2 k.factorial_pos) (Real.rpow_pos_of_pos (by positivity) _)) (pow_pos hρ _)

/-- T₀ in place of M_k: false by `control_drop_neg_one`, at x = 1/2, s = i. -/
theorem wrong_eq_prop4 {x : ℝ} (h0 : 0 < x) (h1 : x < 1) (hP : |Proposition4.Phi x| < Real.sqrt 3 / 2 * Real.pi)
    {s : ℂ} (hs : s.im ≠ 0) (hs0 : -1 < s.re) (hs1 : s.re < 1) :
    ∃ y : ℕ → ℂ, Asymp (yfun x s) y ∧ (∀ u : ℕ → ℂ, Asymp (yfun x s) u → u = y) ∧
      ∃ C : ℝ, ∀ k : ℕ, 1 ≤ k → ‖y k - T x s 0 k‖ ≤ C * ‖T x s 0 k‖ / k := by
  obtain ⟨p, hp, hy⟩ := y_asymp h0 h1 hs hs0
  refine ⟨ycoef x s p, hy, fun u hu => y_unique hy hu, ?_⟩
  obtain ⟨Cd, δ₀, δ₁, hδ, hc⟩ := DarbouxH.step_iii_paper h0 h1 hP hs0 hs1 hp
  obtain ⟨cr, hcr0⟩ := (Proposition4Rate.ratio_isBigO hs).bound
  have hcr : ∀ᶠ k : ℕ in atTop, ‖Proposition4Rate.ratio s k - 1‖ ≤ cr * ‖1 / (k : ℝ)‖ := hcr0
  have hρ : 0 < ‖tau x 0‖ := norm_pos_iff.2 (Proposition4.tau_ne_zero x 0)
  have hρπ : ‖tau x 0‖ < Real.pi := (Proposition4.norm_tau0_lt_pi_iff x).2 hP
  obtain ⟨D, hD⟩ := ccoef_bound ((2 + s) / 2) (r := (‖tau x 0‖ + Real.pi) / 2) (by linarith) (by linarith)
  have hW0 : 0 < Real.exp (-2 * s.im * (Real.pi - (tau x (-1)).arg)) := Real.exp_pos _
  have hu : 0 < |1 - Real.exp (-2 * s.im * (Real.pi - (tau x (-1)).arg))| :=
    abs_pos.2 (sub_ne_zero.2 (weight_ne_one x hs).symm)
  have hc0 : 0 < ‖Kc s 0 * tau x 0 ^ (-(s + 1 / 2)) * Lc x s‖ :=
    norm_pos_iff.2 (mul_ne_zero (mul_ne_zero (Proposition4.Kc_ne_zero s 0) (Proposition4.tau_cpow_ne_zero x 0 _))
      (Lc_ne_zero h0 h1 hs))
  have hK : 0 < ‖K0 x s‖ := norm_pos_iff.2 (K0_ne_zero h0 hs)
  have hT0 : ∀ k : ℕ, ‖T x s 0 k‖ = ‖Kc s 0 * tau x 0 ^ (-(s + 1 / 2)) * Lc x s‖ *
      (‖Proposition4.R (s - 3 / 2) (k + 1)‖ * gfac ‖tau x 0‖ (s.re - 1 / 2) k) := fun k => by
    rw [norm_T_zero, gamma_gfac s hρ]
  have hMk : ∀ k : ℕ, |1 - Real.exp (-2 * s.im * (Real.pi - (tau x (-1)).arg))| * ‖T x s 0 k‖ ≤ ‖Mk x s k‖ :=
    norm_Mk_ge x s
  have hT1 : ∀ k : ℕ, ‖T x s (-1) k‖ = Real.exp (-2 * s.im * (Real.pi - (tau x (-1)).arg)) * ‖T x s 0 k‖ :=
    norm_T_neg_one x s
  have hKa : ∀ k : ℕ, K0 x s * acoef p s k = Proposition4Rate.ratio s k *
      (T x s 0 k * (1 + δ₀ k) + T x s (-1) k * (1 + δ₁ k)) := K0_acoef h0 h1 hs hc
  generalize Real.exp (-2 * s.im * (Real.pi - (tau x (-1)).arg)) = W at hW0 hu hMk hT1
  generalize ‖Kc s 0 * tau x 0 ^ (-(s + 1 / 2)) * Lc x s‖ = c0 at hc0 hT0
  generalize |1 - W| = u at hu hMk
  -- The four eventual facts at k: k ≥ 1, the δ bounds, the ratio bound, and R ∈ [1/2, 2].
  have hev : ∀ᶠ k : ℕ in atTop, 1 ≤ (k : ℝ) ∧ (‖δ₀ k‖ ≤ |Cd| / k ∧ ‖δ₁ k‖ ≤ |Cd| / k) ∧
      ‖Proposition4Rate.ratio s k - 1‖ ≤ |cr| / k ∧
      (1 / 2 ≤ ‖Proposition4.R (s - 3 / 2) (k + 1)‖ ∧ ‖Proposition4.R (s - 3 / 2) (k + 1)‖ ≤ 2) := by
    filter_upwards [eventually_ge_atTop 1, hδ, hcr, R_eventually hs] with k hk hd hr hR
    have hk1 : (1 : ℝ) ≤ k := by exact_mod_cast hk
    have hk0 : (0 : ℝ) ≤ k := by linarith
    refine ⟨hk1, ⟨hd.1.trans (by gcongr; exact le_abs_self _), hd.2.trans (by gcongr; exact le_abs_self _)⟩, ?_, hR⟩
    rw [Real.norm_of_nonneg (by positivity), ← mul_div_assoc, mul_one] at hr
    exact hr.trans (by gcongr; exact le_abs_self _)
  -- Upper bound on a_k for every k.
  obtain ⟨CA, hCA⟩ := all_of_eventually (u := fun k => ‖acoef p s k‖) (g := gfac ‖tau x 0‖ (s.re - 1 / 2))
    (gfac_pos hρ _) (C := (1 + |cr|) * (1 + |Cd|) * (1 + W) * (2 * c0) / ‖K0 x s‖) (by
      filter_upwards [hev] with k hk
      obtain ⟨hk1, ⟨hd0, hd1⟩, hrt, -, hR2⟩ := hk
      have hup := upper_at (hKa k) hk1 hrt hd0 hd1 (hT1 k) hW0.le
      have hT0le : ‖T x s 0 k‖ ≤ 2 * c0 * gfac ‖tau x 0‖ (s.re - 1 / 2) k := by
        rw [hT0 k]
        nlinarith [mul_le_mul_of_nonneg_left hR2 (mul_pos hc0 (gfac_pos hρ (s.re - 1 / 2) k)).le]
      rw [norm_mul] at hup
      show ‖acoef p s k‖ ≤ _
      rw [div_mul_eq_mul_div, le_div_iff₀ hK]
      have hA : 0 ≤ (1 + |cr|) * (1 + |Cd|) * (1 + W) := by positivity
      nlinarith [norm_nonneg (acoef p s k)])
  obtain ⟨E, hE, hprod⟩ := Proposition4.product_bound (a := acoef p s) (b := ccoef ((2 + s) / 2)) hρ
    (show ‖tau x 0‖ < (‖tau x 0‖ + Real.pi) / 2 by linarith) hCA hD
  -- The error bound eventually, then for every k ≥ 1.
  obtain ⟨C, hC⟩ := all_of_eventually_one (u := fun k => ‖ycoef x s p k - Mk x s k‖) (g := fun k => ‖Mk x s k‖ / k)
    (fun k hk => div_pos ((mul_pos hu (norm_pos_iff.2 (T_ne_zero h0 h1 hs 0 k))).trans_le (hMk k))
      (by exact_mod_cast hk))
    (C := 2 * ‖K0 x s‖ * E / (c0 * u) + |cr| + (1 + |cr|) * |Cd| * (1 + W) / u) (by
      filter_upwards [hev, eventually_ge_atTop 1] with k hk hk1'
      obtain ⟨hk1, ⟨hd0, hd1⟩, hrt, hR1, -⟩ := hk
      have hdec : ycoef x s p k - Mk x s k = K0 x s * ((∑ j ∈ Finset.range (k + 1),
          ccoef ((2 + s) / 2) j * acoef p s (k - j)) - ccoef ((2 + s) / 2) 0 * acoef p s k) +
          (Proposition4Rate.ratio s k - 1) * Mk x s k +
          Proposition4Rate.ratio s k * (T x s 0 k * δ₀ k + T x s (-1) k * δ₁ k) := by
        rw [ycoef_eq, ccoef_zero]
        linear_combination hKa k - Proposition4Rate.ratio s k * Mk_eq x s k
      have hg : c0 * gfac ‖tau x 0‖ (s.re - 1 / 2) k ≤ 2 * ‖T x s 0 k‖ := by
        rw [hT0 k]
        nlinarith [mul_le_mul_of_nonneg_left hR1 (mul_pos hc0 (gfac_pos hρ (s.re - 1 / 2) k)).le]
      exact error_at hdec hk1 (hprod k hk1') hrt hd0 hd1 (hT1 k) hW0.le hu (hMk k) hc0 hg hE)
  exact ⟨C, fun k hk => by rw [mul_div_assoc]; exact hC k hk⟩

/-- x = 1 allowed: false at x = 1, s = i, where 0^{−1−i} = 0 in Lean makes M_k = 0. -/
theorem wrong_Mk_ne_zero {x : ℝ} (h0 : 0 < x) (h1 : x ≤ 1) {s : ℂ} (hs : s.im ≠ 0) (k : ℕ) : Mk x s k ≠ 0 := by
  have hu : 0 < |1 - Real.exp (-2 * s.im * (Real.pi - (tau x (-1)).arg))| :=
    abs_pos.2 (sub_ne_zero.2 (weight_ne_one x hs).symm)
  exact norm_pos_iff.1 ((mul_pos hu (norm_pos_iff.2 (T_ne_zero h0 h1 hs 0 k))).trans_le (norm_Mk_ge x s k))

/-- θ = 0 allowed: false at θ = 0, y = M = V = 1, Λ = 1, C = C' = 0, where every hypothesis holds. -/
theorem wrong_two_bounds_absurd {y M V : ℕ → ℂ} {θ Λ C C' : ℝ} (hθ : 0 ≤ θ) (hV : ∀ k, 1 ≤ k → V k ≠ 0)
    (hMV : ∀ k, 1 ≤ k → θ * ‖V k‖ ≤ ‖M k - V k‖) (hM : ∀ k, 1 ≤ k → ‖M k‖ ≤ Λ * ‖V k‖)
    (h1 : ∀ k, 1 ≤ k → ‖y k - M k‖ ≤ C' * ‖M k‖ / k) (h2 : ∀ k, 1 ≤ k → ‖y k - V k‖ ≤ C * ‖V k‖ / k) :
    False := by
  obtain ⟨n, hn⟩ := exists_nat_gt ((|C'| * Λ + |C|) / θ)
  have hk : 1 ≤ n + 1 := by omega
  have hk0 : (0 : ℝ) < ((n + 1 : ℕ) : ℝ) := by positivity
  have hVk := norm_pos_iff.2 (hV _ hk)
  have tri : ‖M (n + 1) - V (n + 1)‖ ≤ ‖y (n + 1) - M (n + 1)‖ + ‖y (n + 1) - V (n + 1)‖ := by
    calc ‖M (n + 1) - V (n + 1)‖ = ‖(y (n + 1) - V (n + 1)) - (y (n + 1) - M (n + 1))‖ := by ring_nf
      _ ≤ ‖y (n + 1) - V (n + 1)‖ + ‖y (n + 1) - M (n + 1)‖ := norm_sub_le _ _
      _ = _ := add_comm _ _
  have e1 : C' * ‖M (n + 1)‖ ≤ |C'| * (Λ * ‖V (n + 1)‖) :=
    (mul_le_mul_of_nonneg_right (le_abs_self _) (norm_nonneg _)).trans
      (mul_le_mul_of_nonneg_left (hM _ hk) (abs_nonneg _))
  have e2 : C * ‖V (n + 1)‖ ≤ |C| * ‖V (n + 1)‖ := mul_le_mul_of_nonneg_right (le_abs_self _) (norm_nonneg _)
  have key : θ * ‖V (n + 1)‖ * ((n + 1 : ℕ) : ℝ) ≤ C' * ‖M (n + 1)‖ + C * ‖V (n + 1)‖ := by
    have h := (hMV _ hk).trans (tri.trans (add_le_add (h1 _ hk) (h2 _ hk)))
    rw [← add_div, le_div_iff₀ hk0] at h
    exact h
  have hθk : |C'| * Λ + |C| < θ * ((n + 1 : ℕ) : ℝ) := by
    rw [div_lt_iff₀ hθ] at hn
    push_cast at hn ⊢
    nlinarith
  nlinarith [mul_lt_mul_of_pos_right hθk hVk]

/-- c = 1 allowed: false at x = 1/2, s = i, c = 1, by `eq_prop4`. -/
theorem wrong_scaled_not_asymp {x : ℝ} (h0 : 0 < x) (h1 : x < 1)
    (hP : |Proposition4.Phi x| < Real.sqrt 3 / 2 * Real.pi) {s : ℂ} (hs : s.im ≠ 0) (hs0 : -1 < s.re)
    (hs1 : s.re < 1) {c : ℂ} (hc0 : c ≠ 0) (hc : c ≠ -1) :
    ¬ ∃ y : ℕ → ℂ, Asymp (yfun x s) y ∧ ∃ C : ℝ, ∀ k : ℕ, 1 ≤ k →
      ‖y k - c * Mk x s k‖ ≤ C * ‖c * Mk x s k‖ / k := by
  rintro ⟨y, hy, C, hC⟩
  obtain ⟨y', -, huniq, C', hC'⟩ := eq_prop4 h0 h1 hP hs hs0 hs1
  obtain rfl := huniq y hy
  have hcn : 0 < ‖c‖ := norm_pos_iff.2 hc0
  refine two_bounds_absurd (M := Mk x s) (V := fun k => c * Mk x s k) (θ := ‖1 - c‖ / ‖c‖) (Λ := 1 / ‖c‖)
    (div_pos (norm_pos_iff.2 (sub_ne_zero.2 hc.symm)) hcn)
    (fun k _ => mul_ne_zero hc0 (Mk_ne_zero h0 h1 hs k)) (fun k _ => le_of_eq ?_) (fun k _ => le_of_eq ?_) hC' hC
  · rw [show Mk x s k - c * Mk x s k = (1 - c) * Mk x s k by ring, norm_mul, norm_mul]
    field_simp
  · rw [norm_mul]
    field_simp

/-- 1 in place of 2: false, 1^{i/2} = 1. -/
theorem wrong_two_cpow_I_half_ne_one : (1 : ℂ) ^ (Complex.I / 2) ≠ 1 := by
  rw [Complex.cpow_def_of_ne_zero two_ne_zero, Ne, Complex.exp_eq_one_iff]
  rintro ⟨n, hn⟩
  have hlog : Complex.log 2 = ((Real.log 2 : ℝ) : ℂ) := by
    rw [Complex.ofReal_log (by norm_num : (0 : ℝ) ≤ 2)]; norm_num
  rw [hlog] at hn
  have him := congrArg Complex.im hn
  simp at him
  rw [Complex.log_re, Complex.norm_ofNat] at him
  have hl0 : 0 < Real.log 2 := Real.log_pos one_lt_two
  have hl1 : Real.log 2 < 1 := by have := Real.log_two_lt_d9; linarith
  have hπ := Real.pi_gt_three
  rcases le_or_gt n 0 with h | h
  · have : (n : ℝ) ≤ 0 := by exact_mod_cast h
    nlinarith
  · have : (1 : ℝ) ≤ n := by exact_mod_cast h
    nlinarith

end DSS.Proposition4Product

end
