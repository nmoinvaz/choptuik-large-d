import Mathlib

/-!
# The λ = 2 mode of GAMMA.md §4 (#1135, FORMAL.md row 10)

GAMMA.md §3's variables at fixed t = −T: s = ρ²/2, ξ = ρ/T = √(2s)/T, τ = −ln T, y = √s·Y, σ = √2·s·S.

Part (a), the s-shift s → s + ε at fixed Y, S, c.
- `shift_y`, `shift_sigma`, `shift_c`: its ε-derivatives at ε = 0 are e^(2τ)ξ⁻²(ξy′ − y),
  e^(2τ)ξ⁻²(ξσ′ − 2σ) and e^(2τ)ξ⁻²·ξc′.
- `delta_y`, `delta_c`: for y = Σ d_j ξ^(2j+1) and c = Σ g_m ξ^(2m), convergent at radius r, and 0 < ξ < r,
  these are e^(2τ)Σ a_k ξ^(2k+1) and e^(2τ)Σ h_m ξ^(2m) with a_k = 2(k+1)d_(k+1), h_m = 2(m+1)g_(m+1).
  The new series converge at every radius below r (`summable_aco`, `summable_hco`), so the perturbation is
  analytic in ξ; it is odd and even (`yshift_odd`, `cshift_even`), and its value h₀ at ξ = 0 is 2g₁ (`hser_zero`).

Part (b), the gauge condition P + ωP′ = −2F², for F continuous and L-periodic, ω ≠ 0 real and L > 0.
- `one_add_I_ne_zero`, `harmonic_iff`, `fourier_solution`, `gauge_harmonics`: harmonic by harmonic,
  (1 + iν_nω)·c_n(P) = c_n(−2F²) with ν_n = 2πn/L, and 1 + iνω ≠ 0 for real ν and ω.
- `gauge_exists_unique`: there is exactly one differentiable L-periodic solution, `Psol`, given by an integral.
- `Psol_contDiff`, `Psol_smooth`: P is C^(n+1) when F² is Cⁿ, and C^∞ when F² is.
- `centre_cancel`, `gauge_fixes_centre`: at ξ = 0, where c = 1 and so Xc = 0, the change
  h₀ + (P + ωP′)c + P·Xc of c vanishes exactly when P + ωP′ = −h₀, and with g₁ = F² the gauge P makes it zero.

Not proved here: g₁ = F², an input from Proposition 5 (ii) (y = 2Fξ + O(ξ³), c = 1 + F²ξ² + O(ξ⁴)); that the time
reparametrization is a symmetry and adds the δy and δc of GAMMA.md §4; part (c), that the sum solves the linearized
inner equations; and that λ = 2 is the growth rate, which stays conditional on Conjecture 1.

Controls, false statements proved false: `control_complex_omega` (1 + iνω = 0 for ω = i), `control_no_weight`
(the shift without the √s weight), `control_aco_index` (a_k = 2k·d_k), `control_drop_omega` (P = −2F²),
`control_no_periodic` (uniqueness without periodicity), `control_gauge_sign` (P + ωP′ = +h₀).
-/

open Real

namespace DSS.Lambda2Mode

/-! ## 1. The s-shift at fixed t -/

/-- The inner variable ξ = ρ/T at heat time s = ρ²/2 and physical time t = −T. -/
noncomputable def xiOf (T s : ℝ) : ℝ := √(2 * s) / T

/-- The heat time s = (Tξ)²/2 of the point ξ at time t = −T. -/
noncomputable def sOf (T ξ : ℝ) : ℝ := (T * ξ) ^ 2 / 2

/-- τ = −ln(−t) at t = −T. -/
noncomputable def tauOf (T : ℝ) : ℝ := -Real.log T

lemma exp_two_tau {T : ℝ} (hT : 0 < T) : Real.exp (2 * tauOf T) = 1 / T ^ 2 := by
  unfold tauOf
  rw [show (2 : ℝ) * -Real.log T = -Real.log T + -Real.log T by ring, Real.exp_add, Real.exp_neg,
    Real.exp_log hT]
  field_simp

lemma sOf_pos {T ξ : ℝ} (hT : 0 < T) (hξ : 0 < ξ) : 0 < sOf T ξ := by unfold sOf; positivity

lemma sqrt_two_sOf {T ξ : ℝ} (hT : 0 < T) (hξ : 0 < ξ) : √(2 * sOf T ξ) = T * ξ := by
  unfold sOf
  rw [show 2 * ((T * ξ) ^ 2 / 2) = (T * ξ) ^ 2 by ring, Real.sqrt_sq (by positivity)]

lemma xiOf_sOf {T ξ : ℝ} (hT : 0 < T) (hξ : 0 < ξ) : xiOf T (sOf T ξ) = ξ := by
  unfold xiOf; rw [sqrt_two_sOf hT hξ]; field_simp

/-- dξ/ds = 1/(T²ξ) at fixed t. -/
lemma hasDerivAt_xiOf {T ξ : ℝ} (hT : 0 < T) (hξ : 0 < ξ) :
    HasDerivAt (fun ε => xiOf T (sOf T ξ + ε)) (1 / (T ^ 2 * ξ)) 0 := by
  have h1 : HasDerivAt (fun ε : ℝ => 2 * (sOf T ξ + ε)) 2 0 := by
    simpa using ((hasDerivAt_id (0 : ℝ)).const_add (sOf T ξ)).const_mul 2
  have hpos : 2 * (sOf T ξ + 0) ≠ 0 := by have := sOf_pos hT hξ; positivity
  have h2 := (h1.sqrt hpos).div_const T
  unfold xiOf
  convert h2 using 1
  rw [add_zero, sqrt_two_sOf hT hξ]
  field_simp

/-- δy: the s-shift at fixed Y of y = √s·Y, Y(s) = u(ξ(s))/√s, is e^{2τ}(ξu′ − u)/ξ². -/
theorem shift_y {T ξ u' : ℝ} {u : ℝ → ℝ} (hT : 0 < T) (hξ : 0 < ξ) (hu : HasDerivAt u u' ξ) :
    HasDerivAt (fun ε => √(sOf T ξ) * (u (xiOf T (sOf T ξ + ε)) / √(sOf T ξ + ε)))
      (Real.exp (2 * tauOf T) / ξ ^ 2 * (ξ * u' - u ξ)) 0 := by
  have hs := sOf_pos hT hξ
  have hφ := HasDerivAt.comp_of_eq (hh₂ := hu) (hh := hasDerivAt_xiOf hT hξ)
    (hy := by rw [add_zero, xiOf_sOf hT hξ])
  have hq : HasDerivAt (fun ε : ℝ => √(sOf T ξ + ε)) (1 / (2 * √(sOf T ξ + 0))) 0 := by
    have := ((hasDerivAt_id (0 : ℝ)).const_add (sOf T ξ)).sqrt (by simp; exact hs.ne')
    simpa using this
  have hq0 : √(sOf T ξ + 0) ≠ 0 := by rw [add_zero]; exact (Real.sqrt_pos.mpr hs).ne'
  have h := (hφ.div hq hq0).const_mul (√(sOf T ξ))
  convert h using 1
  · rfl
  rw [exp_two_tau hT, add_zero, Function.comp_apply, add_zero, xiOf_sOf hT hξ]
  have hsq : √(sOf T ξ) ^ 2 = (T * ξ) ^ 2 / 2 := by rw [Real.sq_sqrt hs.le]; rfl
  have hq1 : 0 < √(sOf T ξ) := Real.sqrt_pos.mpr hs
  field_simp
  rw [Real.sq_sqrt hs.le]
  unfold sOf
  ring

/-- δσ: the s-shift at fixed S of σ = √2·s·S is e^{2τ}(ξv′ − 2v)/ξ². -/
theorem shift_sigma {T ξ v' : ℝ} {v : ℝ → ℝ} (hT : 0 < T) (hξ : 0 < ξ) (hv : HasDerivAt v v' ξ) :
    HasDerivAt (fun ε => √2 * sOf T ξ * (v (xiOf T (sOf T ξ + ε)) / (√2 * (sOf T ξ + ε))))
      (Real.exp (2 * tauOf T) / ξ ^ 2 * (ξ * v' - 2 * v ξ)) 0 := by
  have hs := sOf_pos hT hξ
  have hφ := HasDerivAt.comp_of_eq (hh₂ := hv) (hh := hasDerivAt_xiOf hT hξ)
    (hy := by rw [add_zero, xiOf_sOf hT hξ])
  have hq : HasDerivAt (fun ε : ℝ => √2 * (sOf T ξ + ε)) (√2 * 1) 0 :=
    ((hasDerivAt_id (0 : ℝ)).const_add (sOf T ξ)).const_mul √2
  have hq0 : √2 * (sOf T ξ + 0) ≠ 0 := by rw [add_zero]; positivity
  have h := (hφ.div hq hq0).const_mul (√2 * sOf T ξ)
  convert h using 1
  · rfl
  rw [exp_two_tau hT, Function.comp_apply, add_zero, xiOf_sOf hT hξ]
  field_simp
  unfold sOf
  ring

/-- δc: the s-shift at fixed c is e^{2τ}·ξw′/ξ². -/
theorem shift_c {T ξ w' : ℝ} {w : ℝ → ℝ} (hT : 0 < T) (hξ : 0 < ξ) (hw : HasDerivAt w w' ξ) :
    HasDerivAt (fun ε => w (xiOf T (sOf T ξ + ε))) (Real.exp (2 * tauOf T) / ξ ^ 2 * (ξ * w')) 0 := by
  have h := HasDerivAt.comp_of_eq (hh₂ := hw) (hh := hasDerivAt_xiOf hT hξ)
    (hy := by rw [add_zero, xiOf_sOf hT hξ])
  convert h using 1
  · rfl
  rw [exp_two_tau hT]
  field_simp

/-! ## 2. Part (a): the coefficients of the s-shift -/

/-- A majorant for the termwise derivative: |b_n e_n x^(e_n−1)| ≤ e_n|b_n|r^(e_n)/r for |x| ≤ r. -/
lemma norm_deriv_term_le {b : ℕ → ℝ} {e : ℕ → ℕ} {r x : ℝ} (hr : 0 < r) (hx : |x| ≤ r) (n : ℕ) :
    ‖b n * ((e n : ℝ) * x ^ (e n - 1))‖ ≤ (e n : ℝ) * |b n| * r ^ e n / r := by
  rcases Nat.eq_zero_or_pos (e n) with h | h
  · simp [h]
  · obtain ⟨k, hk⟩ : ∃ k, e n = k + 1 := ⟨e n - 1, by omega⟩
    rw [hk, Nat.add_sub_cancel, norm_mul, norm_mul, Real.norm_eq_abs, Real.norm_eq_abs, Real.norm_eq_abs,
      abs_pow, Nat.abs_cast, pow_succ]
    rw [show ((k + 1 : ℕ) : ℝ) * |b n| * (r ^ k * r) / r = |b n| * (((k + 1 : ℕ) : ℝ) * r ^ k) by
      field_simp]
    gcongr

/-- Termwise differentiation of Σ b_n x^(e_n) for |x| < r, when Σ e_n|b_n|r^(e_n) converges and e_n = 0
only for n = 0. -/
theorem hasDerivAt_series {b : ℕ → ℝ} {e : ℕ → ℕ} (he : ∀ n, e n = 0 → n = 0) {r : ℝ}
    (hu : Summable fun n => (e n : ℝ) * |b n| * r ^ e n) {x : ℝ} (hx : |x| < r) :
    HasDerivAt (fun z => ∑' n, b n * z ^ e n) (∑' n, b n * ((e n : ℝ) * x ^ (e n - 1))) x := by
  have hr : 0 < r := (abs_nonneg x).trans_lt hx
  have h0 : (0 : ℝ) ∈ Set.Ioo (-r) r := ⟨by linarith, hr⟩
  refine hasDerivAt_tsum_of_isPreconnected (hu.div_const r) isOpen_Ioo isPreconnected_Ioo
    (fun n z _ => (hasDerivAt_pow (e n) z).const_mul (b n)) ?_ h0 ?_ (abs_lt.mp hx)
  · intro n z hz
    exact norm_deriv_term_le hr (abs_lt.mpr hz).le n
  · refine summable_of_ne_finset_zero (s := {0}) fun n hn => ?_
    have : e n ≠ 0 := fun h => hn (by simp [he n h])
    simp [this]

/-- Σ b_n x^(e_n) converges for |x| < r under the hypotheses of `hasDerivAt_series`. -/
theorem summable_series {b : ℕ → ℝ} {e : ℕ → ℕ} (he : ∀ n, e n = 0 → n = 0) {r : ℝ}
    (hu : Summable fun n => (e n : ℝ) * |b n| * r ^ e n) {x : ℝ} (hx : |x| < r) :
    Summable fun n => b n * x ^ e n := by
  have hr : 0 < r := (abs_nonneg x).trans_lt hx
  have h0 : (0 : ℝ) ∈ Set.Ioo (-r) r := ⟨by linarith, hr⟩
  refine summable_of_summable_hasDerivAt_of_isPreconnected (g := fun n z => b n * z ^ e n)
    (g' := fun n z => b n * ((e n : ℝ) * z ^ (e n - 1))) (hu.div_const r) isOpen_Ioo isPreconnected_Ioo
    (fun n z _ => (hasDerivAt_pow (e n) z).const_mul (b n)) ?_ h0 ?_ (abs_lt.mp hx)
  · intro n z hz
    exact norm_deriv_term_le hr (abs_lt.mpr hz).le n
  · refine summable_of_ne_finset_zero (s := {0}) fun n hn => ?_
    have : e n ≠ 0 := fun h => hn (by simp [he n h])
    simp [this]

/-- The termwise derivative converges absolutely for |x| ≤ r. -/
theorem summable_series_deriv {b : ℕ → ℝ} {e : ℕ → ℕ} {r : ℝ} (hr : 0 < r)
    (hu : Summable fun n => (e n : ℝ) * |b n| * r ^ e n) {x : ℝ} (hx : |x| ≤ r) :
    Summable fun n => b n * ((e n : ℝ) * x ^ (e n - 1)) :=
  .of_norm_bounded (hu.div_const r) (norm_deriv_term_le hr hx)

/-- x·Σ b_n e_n x^(e_n−1) = Σ e_n b_n x^(e_n). -/
lemma mul_series_deriv (b : ℕ → ℝ) (e : ℕ → ℕ) (x : ℝ) :
    x * ∑' n, b n * ((e n : ℝ) * x ^ (e n - 1)) = ∑' n, (e n : ℝ) * b n * x ^ e n := by
  rw [← tsum_mul_left]
  congr 1; ext n
  rcases Nat.eq_zero_or_pos (e n) with h | h
  · simp [h]
  · obtain ⟨k, hk⟩ : ∃ k, e n = k + 1 := ⟨e n - 1, by omega⟩
    rw [hk, Nat.add_sub_cancel, pow_succ]; ring

/-- The inner series y = Σ_j d_j ξ^(2j+1) at fixed θ. -/
noncomputable def yser (d : ℕ → ℝ) (x : ℝ) : ℝ := ∑' j, d j * x ^ (2 * j + 1)

/-- The inner series c = Σ_m g_m ξ^(2m) at fixed θ. -/
noncomputable def cser (g : ℕ → ℝ) (x : ℝ) : ℝ := ∑' m, g m * x ^ (2 * m)

/-- GAMMA.md §4: a_k = 2(k+1)d_(k+1). -/
def aco (d : ℕ → ℝ) (k : ℕ) : ℝ := 2 * (k + 1) * d (k + 1)

/-- GAMMA.md §4: h_m = 2(m+1)g_(m+1). -/
def hco (g : ℕ → ℝ) (m : ℕ) : ℝ := 2 * (m + 1) * g (m + 1)

lemma yser_eq (d : ℕ → ℝ) : yser d = fun z => ∑' j, d j * z ^ ((fun j => 2 * j + 1) j) := rfl

lemma cser_eq (g : ℕ → ℝ) : cser g = fun z => ∑' m, g m * z ^ ((fun m => 2 * m) m) := rfl

lemma hyp_y {d : ℕ → ℝ} {r : ℝ} (hd : Summable fun j : ℕ => (2 * (j : ℝ) + 1) * |d j| * r ^ (2 * j + 1)) :
    Summable fun j => (((fun j => 2 * j + 1) j : ℕ) : ℝ) * |d j| * r ^ ((fun j => 2 * j + 1) j) := by
  simpa using hd

lemma hyp_c {g : ℕ → ℝ} {r : ℝ} (hg : Summable fun m : ℕ => (2 * (m : ℝ)) * |g m| * r ^ (2 * m)) :
    Summable fun m => (((fun m => 2 * m) m : ℕ) : ℝ) * |g m| * r ^ ((fun m => 2 * m) m) := by
  simpa using hg

theorem hasDerivAt_yser {d : ℕ → ℝ} {r x : ℝ}
    (hd : Summable fun j : ℕ => (2 * (j : ℝ) + 1) * |d j| * r ^ (2 * j + 1)) (hx : |x| < r) :
    HasDerivAt (yser d) (∑' j, d j * ((2 * (j : ℝ) + 1) * x ^ (2 * j))) x := by
  have h := hasDerivAt_series (e := fun j => 2 * j + 1) (by omega) (hyp_y hd) hx
  rw [yser_eq]
  convert h using 3 with j
  push_cast; simp

theorem hasDerivAt_cser {g : ℕ → ℝ} {r x : ℝ}
    (hg : Summable fun m : ℕ => (2 * (m : ℝ)) * |g m| * r ^ (2 * m)) (hx : |x| < r) :
    HasDerivAt (cser g) (∑' m, g m * (((2 * m : ℕ) : ℝ) * x ^ (2 * m - 1))) x := by
  rw [cser_eq]
  exact hasDerivAt_series (e := fun m => 2 * m) (by omega) (hyp_c hg) hx

/-- The majorant of the a-series: |a_k x^(2k+1)| ≤ (2(k+1)+1)|d_(k+1)|r^(2(k+1)+1)/r² for |x| ≤ r. -/
lemma norm_aco_le {d : ℕ → ℝ} {r x : ℝ} (hr : 0 < r) (hx : |x| ≤ r) (k : ℕ) :
    ‖aco d k * x ^ (2 * k + 1)‖ ≤
      (2 * ((k + 1 : ℕ) : ℝ) + 1) * |d (k + 1)| * r ^ (2 * (k + 1) + 1) / r ^ 2 := by
  unfold aco
  rw [Real.norm_eq_abs, abs_mul, abs_mul, abs_mul, abs_pow, abs_of_pos (by positivity : (0 : ℝ) < 2),
    abs_of_pos (by positivity : (0 : ℝ) < k + 1)]
  rw [show 2 * (k + 1) + 1 = 2 * k + 1 + 2 by ring, pow_add r]
  push_cast
  rw [show (2 * ((k : ℝ) + 1) + 1) * |d (k + 1)| * (r ^ (2 * k + 1) * r ^ 2) / r ^ 2 =
    (2 * ((k : ℝ) + 1) + 1) * |d (k + 1)| * r ^ (2 * k + 1) by field_simp]
  have h1 : |x| ^ (2 * k + 1) ≤ r ^ (2 * k + 1) := pow_le_pow_left₀ (abs_nonneg x) hx _
  have h2 : 0 ≤ |d (k + 1)| := abs_nonneg _
  nlinarith [mul_le_mul_of_nonneg_left h1 h2, pow_nonneg (abs_nonneg x) (2 * k + 1)]

/-- The a-series converges absolutely for |x| ≤ r: δy is analytic on the same disc as y. -/
theorem summable_aco {d : ℕ → ℝ} {r x : ℝ} (hr : 0 < r)
    (hd : Summable fun j : ℕ => (2 * (j : ℝ) + 1) * |d j| * r ^ (2 * j + 1)) (hx : |x| ≤ r) :
    Summable fun k => aco d k * x ^ (2 * k + 1) := by
  have hs := ((summable_nat_add_iff 1).mpr hd).div_const (r ^ 2)
  exact .of_norm_bounded hs (norm_aco_le hr hx)

/-- The majorant of the h-series: |h_m x^(2m)| ≤ 2(m+1)|g_(m+1)|r^(2(m+1))/r² for |x| ≤ r. -/
lemma norm_hco_le {g : ℕ → ℝ} {r x : ℝ} (hr : 0 < r) (hx : |x| ≤ r) (m : ℕ) :
    ‖hco g m * x ^ (2 * m)‖ ≤ 2 * ((m + 1 : ℕ) : ℝ) * |g (m + 1)| * r ^ (2 * (m + 1)) / r ^ 2 := by
  unfold hco
  rw [Real.norm_eq_abs, abs_mul, abs_mul, abs_mul, abs_pow, abs_of_pos (by positivity : (0 : ℝ) < 2),
    abs_of_pos (by positivity : (0 : ℝ) < m + 1)]
  rw [show 2 * (m + 1) = 2 * m + 2 by ring, pow_add r]
  push_cast
  rw [show 2 * ((m : ℝ) + 1) * |g (m + 1)| * (r ^ (2 * m) * r ^ 2) / r ^ 2 =
    2 * ((m : ℝ) + 1) * |g (m + 1)| * r ^ (2 * m) by field_simp]
  have h1 : |x| ^ (2 * m) ≤ r ^ (2 * m) := pow_le_pow_left₀ (abs_nonneg x) hx _
  have h2 : 0 ≤ 2 * ((m : ℝ) + 1) * |g (m + 1)| := by positivity
  nlinarith [mul_le_mul_of_nonneg_left h1 h2]

/-- The h-series converges absolutely for |x| ≤ r: δc is analytic on the same disc as c. -/
theorem summable_hco {g : ℕ → ℝ} {r x : ℝ} (hr : 0 < r)
    (hg : Summable fun m : ℕ => (2 * (m : ℝ)) * |g m| * r ^ (2 * m)) (hx : |x| ≤ r) :
    Summable fun m => hco g m * x ^ (2 * m) := by
  have hs := ((summable_nat_add_iff 1).mpr hg).div_const (r ^ 2)
  exact .of_norm_bounded hs (norm_hco_le hr hx)

/-- Part (a) for y: ξy′ − y = ξ²·Σ_k a_k ξ^(2k+1), a_k = 2(k+1)d_(k+1). -/
theorem y_shift_series {d : ℕ → ℝ} {r x : ℝ}
    (hd : Summable fun j : ℕ => (2 * (j : ℝ) + 1) * |d j| * r ^ (2 * j + 1)) (hx : |x| < r) :
    x * deriv (yser d) x - yser d x = x ^ 2 * ∑' k, aco d k * x ^ (2 * k + 1) := by
  have hr : 0 < r := (abs_nonneg x).trans_lt hx
  rw [(hasDerivAt_yser hd hx).deriv]
  have h1 : HasSum (fun j => d j * ((2 * (j : ℝ) + 1) * x ^ (2 * j)))
      (∑' j, d j * ((2 * (j : ℝ) + 1) * x ^ (2 * j))) := by
    have := summable_series_deriv (e := fun j => 2 * j + 1) hr (hyp_y hd) hx.le
    refine Summable.hasSum ?_
    convert this using 2 with j
    push_cast; simp
  have h2 : HasSum (fun j => d j * x ^ (2 * j + 1)) (yser d x) :=
    (summable_series (e := fun j => 2 * j + 1) (by omega) (hyp_y hd) hx).hasSum
  have h3 := (h1.mul_left x).sub h2
  have h4 := (hasSum_nat_add_iff' 1).mpr h3
  simp only [Finset.range_one, Finset.sum_singleton, CharP.cast_eq_zero, mul_zero, zero_add, pow_zero,
    mul_one, pow_one] at h4
  rw [show x * d 0 - d 0 * x = 0 by ring, sub_zero] at h4
  have h5 := ((summable_aco hr hd hx.le).hasSum).mul_left (x ^ 2)
  refine h4.unique ?_
  convert h5 using 2 with k
  unfold aco; push_cast; ring

/-- Part (a) for c: ξc′ = ξ²·Σ_m h_m ξ^(2m), h_m = 2(m+1)g_(m+1). -/
theorem c_shift_series {g : ℕ → ℝ} {r x : ℝ}
    (hg : Summable fun m : ℕ => (2 * (m : ℝ)) * |g m| * r ^ (2 * m)) (hx : |x| < r) :
    x * deriv (cser g) x = x ^ 2 * ∑' m, hco g m * x ^ (2 * m) := by
  have hr : 0 < r := (abs_nonneg x).trans_lt hx
  rw [(hasDerivAt_cser hg hx).deriv]
  have h1 : HasSum (fun m => g m * (((2 * m : ℕ) : ℝ) * x ^ (2 * m - 1)))
      (∑' m, g m * (((2 * m : ℕ) : ℝ) * x ^ (2 * m - 1))) :=
    (summable_series_deriv (e := fun m => 2 * m) hr (hyp_c hg) hx.le).hasSum
  have h3 := h1.mul_left x
  have h4 := (hasSum_nat_add_iff' 1).mpr h3
  simp only [Finset.range_one, Finset.sum_singleton, CharP.cast_eq_zero, mul_zero, zero_mul,
    sub_zero] at h4
  have h5 := ((summable_hco hr hg hx.le).hasSum).mul_left (x ^ 2)
  refine h4.unique ?_
  convert h5 using 2 with m
  unfold hco
  rw [show 2 * (m + 1) - 1 = 2 * m + 1 by omega, pow_succ, show 2 * (m + 1) = 2 * m + 2 by ring]
  push_cast; ring

/-- At ξ = 0 the c-series of the s-shift is h₀ = 2g₁. -/
theorem hser_zero (g : ℕ → ℝ) : ∑' m, hco g m * (0 : ℝ) ^ (2 * m) = 2 * g 1 := by
  rw [tsum_eq_single 0 (fun m hm => by simp [hm])]
  simp [hco]

/-- GAMMA.md §4, part (a) for y: the s-shift of y = Σ_j d_j ξ^(2j+1) is e^(2τ)·Σ_k a_k ξ^(2k+1),
a_k = 2(k+1)d_(k+1), at every 0 < ξ < r. -/
theorem delta_y {T ξ r : ℝ} {d : ℕ → ℝ} (hT : 0 < T)
    (hd : Summable fun j : ℕ => (2 * (j : ℝ) + 1) * |d j| * r ^ (2 * j + 1)) (hξ : 0 < ξ) (hξr : ξ < r) :
    HasDerivAt (fun ε => √(sOf T ξ) * (yser d (xiOf T (sOf T ξ + ε)) / √(sOf T ξ + ε)))
      (Real.exp (2 * tauOf T) * ∑' k, aco d k * ξ ^ (2 * k + 1)) 0 := by
  have hx : |ξ| < r := by rwa [abs_of_pos hξ]
  have h := shift_y hT hξ (hasDerivAt_yser hd hx).differentiableAt.hasDerivAt
  convert h using 1
  rw [y_shift_series hd hx]
  field_simp

/-- GAMMA.md §4, part (a) for c: the s-shift of c = Σ_m g_m ξ^(2m) is e^(2τ)·Σ_m h_m ξ^(2m),
h_m = 2(m+1)g_(m+1), at every 0 < ξ < r. -/
theorem delta_c {T ξ r : ℝ} {g : ℕ → ℝ} (hT : 0 < T)
    (hg : Summable fun m : ℕ => (2 * (m : ℝ)) * |g m| * r ^ (2 * m)) (hξ : 0 < ξ) (hξr : ξ < r) :
    HasDerivAt (fun ε => cser g (xiOf T (sOf T ξ + ε)))
      (Real.exp (2 * tauOf T) * ∑' m, hco g m * ξ ^ (2 * m)) 0 := by
  have hx : |ξ| < r := by rwa [abs_of_pos hξ]
  have h := shift_c hT hξ (hasDerivAt_cser hg hx).differentiableAt.hasDerivAt
  convert h using 1
  rw [c_shift_series hg hx]
  field_simp

/-- The y-part of the s-shift is odd in ξ. -/
theorem yshift_odd (d : ℕ → ℝ) (x : ℝ) :
    ∑' k, aco d k * (-x) ^ (2 * k + 1) = -∑' k, aco d k * x ^ (2 * k + 1) := by
  rw [← tsum_neg]
  congr 1; ext k
  rw [Odd.neg_pow (odd_two_mul_add_one k)]; ring

/-- The c-part of the s-shift is even in ξ. -/
theorem cshift_even (g : ℕ → ℝ) (x : ℝ) :
    ∑' m, hco g m * (-x) ^ (2 * m) = ∑' m, hco g m * x ^ (2 * m) := by
  congr 1; ext m
  rw [Even.neg_pow (even_two_mul m)]

/-! ## 3. Part (b): the gauge condition P + ωP′ = −2F² -/

/-- 1 + iνω ≠ 0 for real ν and ω: its real part is 1. -/
theorem one_add_I_ne_zero (ν ω : ℝ) : (1 : ℂ) + Complex.I * ν * ω ≠ 0 := by
  intro h
  have := congrArg Complex.re h
  simp at this

/-- The harmonic p·e^(iνθ) has derivative iν·p·e^(iνθ). -/
lemma hasDerivAt_harmonic (p : ℂ) (ν θ : ℝ) :
    HasDerivAt (fun t : ℝ => p * Complex.exp (Complex.I * ν * t))
      (Complex.I * ν * (p * Complex.exp (Complex.I * ν * θ))) θ := by
  have h := (((hasDerivAt_id θ).ofReal_comp).const_mul (Complex.I * ν)).cexp.const_mul p
  convert h using 1
  · simp only [id_eq]
  · simp only [id_eq, Complex.ofReal_one, mul_one]
    ring

/-- Harmonic by harmonic: P = p·e^(iνθ) solves P + ωP′ = q·e^(iνθ) exactly when p = q/(1 + iνω). -/
theorem harmonic_iff (p q : ℂ) (ν ω : ℝ) :
    (∀ θ : ℝ, p * Complex.exp (Complex.I * ν * θ) +
        ω * deriv (fun t : ℝ => p * Complex.exp (Complex.I * ν * t)) θ = q * Complex.exp (Complex.I * ν * θ)) ↔
      p = q / (1 + Complex.I * ν * ω) := by
  have hne := one_add_I_ne_zero ν ω
  simp_rw [(hasDerivAt_harmonic p ν _).deriv]
  constructor
  · intro h
    have h0 := h 0
    simp only [Complex.ofReal_zero, mul_zero, Complex.exp_zero, mul_one] at h0
    rw [eq_div_iff hne]; linear_combination h0
  · intro h θ
    rw [h]; field_simp

/-- Linearity of `fourierCoeffOn` for continuous functions. -/
lemma fourierCoeffOn_add {L : ℝ} (hL : 0 < L) {f g : ℝ → ℂ} (hf : Continuous f) (hg : Continuous g) (n : ℤ) :
    fourierCoeffOn hL (fun t => f t + g t) n = fourierCoeffOn hL f n + fourierCoeffOn hL g n := by
  have hc : Continuous fun x : ℝ => fourier (-n) (x : AddCircle (L - 0)) :=
    (map_continuous (fourier (-n))).comp (AddCircle.continuous_mk' _)
  simp_rw [fourierCoeffOn_eq_integral, smul_add]
  rw [intervalIntegral.integral_add, smul_add]
  · exact (hc.smul hf).intervalIntegrable _ _
  · exact (hc.smul hg).intervalIntegrable _ _

/-- The Fourier coefficients of the derivative of an L-periodic C¹ function: c_n(P′) = iν_n·c_n(P),
ν_n = 2πn/L. -/
theorem fourierCoeffOn_deriv {L : ℝ} (hL : 0 < L) {P P' : ℝ → ℂ} (hP : ∀ θ, HasDerivAt P (P' θ) θ)
    (hP' : Continuous P') (hper : P L = P 0) (n : ℤ) :
    fourierCoeffOn hL P' n = Complex.I * (2 * π * n / L : ℝ) * fourierCoeffOn hL P n := by
  rcases eq_or_ne n 0 with rfl | hn
  · rw [fourierCoeffOn_eq_integral]
    simp only [neg_zero, fourier_zero, one_smul, Int.cast_zero, mul_zero, zero_div, Complex.ofReal_zero,
      zero_mul]
    rw [intervalIntegral.integral_eq_sub_of_hasDerivAt (fun x _ => hP x) (hP'.intervalIntegrable _ _), hper,
      sub_self, smul_zero]
  · have h := fourierCoeffOn_of_hasDerivAt hL hn (fun x _ => hP x) (hP'.intervalIntegrable 0 L)
    rw [hper, sub_self, mul_zero, zero_sub] at h
    have hn' : (n : ℂ) ≠ 0 := by exact_mod_cast hn
    have hL' : (L : ℂ) ≠ 0 := by exact_mod_cast hL.ne'
    have hπ : (π : ℂ) ≠ 0 := by exact_mod_cast Real.pi_ne_zero
    rw [h]
    push_cast
    field_simp
    ring_nf

/-- Part (b), harmonic by harmonic: an L-periodic C¹ solution of P + ωP′ = R has the Fourier coefficients
c_n(P) = c_n(R)/(1 + iν_nω), ν_n = 2πn/L, and 1 + iν_nω ≠ 0. -/
theorem fourier_solution {L ω : ℝ} (hL : 0 < L) {P P' R : ℝ → ℂ} (hP : ∀ θ, HasDerivAt P (P' θ) θ)
    (hP' : Continuous P') (hper : P L = P 0) (hR : ∀ θ, P θ + ω * P' θ = R θ) (n : ℤ) :
    fourierCoeffOn hL P n = fourierCoeffOn hL R n / (1 + Complex.I * (2 * π * n / L : ℝ) * ω) := by
  have hPc : Continuous P := continuous_iff_continuousAt.mpr fun θ => (hP θ).continuousAt
  have hRe : R = fun t => P t + (ω : ℂ) * P' t := funext fun t => (hR t).symm
  have hadd := fourierCoeffOn_add hL (g := fun t => (ω : ℂ) * P' t) hPc (continuous_const.mul hP') n
  rw [eq_div_iff (one_add_I_ne_zero _ ω), hRe, hadd, fourierCoeffOn.const_mul,
    fourierCoeffOn_deriv hL hP hP' hper]
  ring

/-- The periodic solution of P + ωP′ = R:
P(θ) = e^(−θ/ω)/(ω(1 − e^(−L/ω)))·∫_(θ−L)^θ e^(u/ω)R(u) du. -/
noncomputable def Psol (ω L : ℝ) (R : ℝ → ℝ) (θ : ℝ) : ℝ :=
  Real.exp (-θ / ω) / (ω * (1 - Real.exp (-L / ω))) * ∫ u in (θ - L)..θ, Real.exp (u / ω) * R u

lemma one_sub_exp_ne {ω L : ℝ} (hω : ω ≠ 0) (hL : L ≠ 0) : 1 - Real.exp (-L / ω) ≠ 0 := by
  intro h
  have h1 : Real.exp (-L / ω) = 1 := by linarith
  rw [Real.exp_eq_one_iff] at h1
  rcases div_eq_zero_iff.mp h1 with h2 | h2
  · exact hL (by linarith)
  · exact hω h2

/-- P′ = (R − P)/ω for the solution `Psol`. -/
theorem hasDerivAt_Psol {ω L : ℝ} {R : ℝ → ℝ} (hω : ω ≠ 0) (hL : L ≠ 0) (hR : Continuous R)
    (hper : Function.Periodic R L) (θ : ℝ) :
    HasDerivAt (Psol ω L R) ((R θ - Psol ω L R θ) / ω) θ := by
  set f : ℝ → ℝ := fun u => Real.exp (u / ω) * R u with hf
  have hfc : Continuous f := (Real.continuous_exp.comp (continuous_id.div_const ω)).mul hR
  have hG : (fun x => ∫ u in (x - L)..x, f u) =
      fun x => (∫ u in (0 : ℝ)..x, f u) - ∫ u in (0 : ℝ)..(x - L), f u := by
    funext x
    rw [intervalIntegral.integral_interval_sub_left (hfc.intervalIntegrable _ _) (hfc.intervalIntegrable _ _)]
  have hF0 : ∀ x, HasDerivAt (fun x => ∫ u in (0 : ℝ)..x, f u) (f x) x :=
    fun x => (hfc.integral_hasStrictDerivAt 0 x).hasDerivAt
  have hGd : HasDerivAt (fun x => ∫ u in (x - L)..x, f u) (f θ - f (θ - L)) θ := by
    have h2 := (hF0 (θ - L)).comp θ ((hasDerivAt_id θ).sub_const L)
    rw [hG]
    convert (hF0 θ).sub h2 using 1
    · rfl
    · simp
  have hE : HasDerivAt (fun x => Real.exp (-x / ω)) (Real.exp (-θ / ω) * (-1 / ω)) θ := by
    have := ((hasDerivAt_id θ).neg.div_const ω).exp
    simpa using this
  have hP := (hE.div_const (ω * (1 - Real.exp (-L / ω)))).mul hGd
  have hne := one_sub_exp_ne hω hL
  have hfL : f (θ - L) = Real.exp (-L / ω) * f θ := by
    simp only [hf, hper.sub_eq]
    rw [← mul_assoc, ← Real.exp_add]
    congr 2; ring
  unfold Psol
  convert hP using 1
  rw [hfL]
  simp only [hf]
  set G := ∫ u in (θ - L)..θ, Real.exp (u / ω) * R u
  have he1 : Real.exp (-θ / ω) ≠ 0 := (Real.exp_pos _).ne'
  have ha : Real.exp (θ / ω) = 1 / Real.exp (-θ / ω) := by
    rw [eq_div_iff he1, ← Real.exp_add]; simp [neg_div]
  rw [ha]
  generalize Real.exp (-θ / ω) = e1 at he1 ⊢
  generalize Real.exp (-L / ω) = q at hne ⊢
  field_simp
  ring

/-- `Psol` is L-periodic. -/
theorem Psol_periodic {ω L : ℝ} {R : ℝ → ℝ} (hper : Function.Periodic R L) :
    Function.Periodic (Psol ω L R) L := by
  intro θ
  unfold Psol
  have h1 : ∫ u in (θ + L - L)..(θ + L), Real.exp (u / ω) * R u =
      Real.exp (L / ω) * ∫ u in (θ - L)..θ, Real.exp (u / ω) * R u := by
    rw [show θ + L - L = θ - L + L by ring, ← intervalIntegral.integral_comp_add_right,
      ← intervalIntegral.integral_const_mul]
    congr 1; ext u
    rw [hper u, ← mul_assoc, ← Real.exp_add]
    congr 2; ring
  rw [h1, show -(θ + L) / ω = -θ / ω + -L / ω by ring, Real.exp_add]
  have hb : Real.exp (-L / ω) * Real.exp (L / ω) = 1 := by rw [← Real.exp_add]; simp [neg_div]
  set G := ∫ u in (θ - L)..θ, Real.exp (u / ω) * R u
  linear_combination (Real.exp (-θ / ω) / (ω * (1 - Real.exp (-L / ω))) * G) * hb

/-- Part (b), existence: `Psol` solves P + ωP′ = R. -/
theorem Psol_solves {ω L : ℝ} {R : ℝ → ℝ} (hω : ω ≠ 0) (hL : L ≠ 0) (hR : Continuous R)
    (hper : Function.Periodic R L) (θ : ℝ) :
    Psol ω L R θ + ω * deriv (Psol ω L R) θ = R θ := by
  rw [(hasDerivAt_Psol hω hL hR hper θ).deriv]
  field_simp
  ring

/-- Part (b), uniqueness: two differentiable L-periodic solutions of P + ωP′ = R agree. -/
theorem solution_unique {ω L : ℝ} (hω : ω ≠ 0) (hL : L ≠ 0) {P Q R : ℝ → ℝ} (hP : Differentiable ℝ P)
    (hQ : Differentiable ℝ Q) (hPp : Function.Periodic P L) (hQp : Function.Periodic Q L)
    (hPR : ∀ θ, P θ + ω * deriv P θ = R θ) (hQR : ∀ θ, Q θ + ω * deriv Q θ = R θ) : P = Q := by
  have hEd : ∀ x, HasDerivAt (fun x => Real.exp (x / ω) * (P x - Q x))
      (Real.exp (x / ω) * (1 / ω) * (P x - Q x) + Real.exp (x / ω) * (deriv P x - deriv Q x)) x := by
    intro x
    have h1 := ((hasDerivAt_id x).div_const ω).exp
    have h2 := (hP x).hasDerivAt.sub (hQ x).hasDerivAt
    convert h1.mul h2 using 1
    · funext y; simp
    · simp
  have hE0 : ∀ x, deriv (fun x => Real.exp (x / ω) * (P x - Q x)) x = 0 := by
    intro x
    rw [(hEd x).deriv]
    have h1 := hPR x
    have h2 := hQR x
    field_simp
    linear_combination Real.exp (x / ω) * (h1 - h2)
  have hEc : Differentiable ℝ (fun x => Real.exp (x / ω) * (P x - Q x)) := fun x => (hEd x).differentiableAt
  funext θ
  have h1 := is_const_of_deriv_eq_zero hEc hE0 (θ + L) θ
  simp only [hPp θ, hQp θ] at h1
  have hne : Real.exp ((θ + L) / ω) ≠ Real.exp (θ / ω) := by
    intro h
    have h3 := Real.exp_injective h
    rw [add_div] at h3
    have : L / ω = 0 := by linarith
    rcases div_eq_zero_iff.mp this with h4 | h4
    · exact hL h4
    · exact hω h4
  have h2 : (Real.exp ((θ + L) / ω) - Real.exp (θ / ω)) * (P θ - Q θ) = 0 := by linear_combination h1
  rcases mul_eq_zero.mp h2 with h | h
  · exact absurd (sub_eq_zero.mp h) hne
  · linarith

/-- P is C^(n+1) when R is C^n: P is as smooth as F². -/
theorem Psol_contDiff {ω L : ℝ} {R : ℝ → ℝ} (hω : ω ≠ 0) (hL : L ≠ 0) (hR0 : Continuous R)
    (hper : Function.Periodic R L) (n : ℕ) (hR : ContDiff ℝ n R) : ContDiff ℝ (n + 1) (Psol ω L R) := by
  have hdiff : Differentiable ℝ (Psol ω L R) := fun θ => (hasDerivAt_Psol hω hL hR0 hper θ).differentiableAt
  have hderiv : deriv (Psol ω L R) = fun θ => (R θ - Psol ω L R θ) / ω :=
    funext fun θ => (hasDerivAt_Psol hω hL hR0 hper θ).deriv
  induction n with
  | zero =>
    rw [contDiff_succ_iff_deriv]
    refine ⟨hdiff, fun h => by simp at h, ?_⟩
    rw [hderiv]
    exact contDiff_zero.mpr ((hR0.sub hdiff.continuous).div_const ω)
  | succ k ih =>
    rw [contDiff_succ_iff_deriv]
    refine ⟨hdiff, fun h => by simp at h, ?_⟩
    rw [hderiv]
    have hPk := ih (hR.of_le (by norm_cast; omega))
    have hRk : ContDiff ℝ ((k : WithTop ℕ∞) + 1) R := by exact_mod_cast hR
    exact_mod_cast (hRk.sub hPk).div_const ω

/-- P is C^∞ when R is. -/
theorem Psol_smooth {ω L : ℝ} {R : ℝ → ℝ} (hω : ω ≠ 0) (hL : L ≠ 0) (hper : Function.Periodic R L)
    (hR : ContDiff ℝ ((⊤ : ℕ∞) : WithTop ℕ∞) R) :
    ContDiff ℝ ((⊤ : ℕ∞) : WithTop ℕ∞) (Psol ω L R) :=
  contDiff_infty.mpr fun n => (Psol_contDiff hω hL hR.continuous hper n (contDiff_infty.mp hR n)).of_le
    (by norm_cast; omega)

/-- At ξ = 0, where c = 1 and so Xc = 0, the change h₀ of c by the s-shift and the change
(P + ωP′)c + P·Xc by the reparametrization cancel exactly when P + ωP′ = −h₀. -/
theorem centre_cancel {P : ℝ → ℝ} {c : ℝ → ℝ → ℝ} {ω θ h0 : ℝ} (hc : ∀ t, c 0 t = 1) :
    h0 + (P θ + ω * deriv P θ) * c 0 θ +
        P θ * (0 * deriv (fun x => c x θ) 0 + ω * deriv (fun t => c 0 t) θ) = 0 ↔
      P θ + ω * deriv P θ = -h0 := by
  have h1 : (fun t => c 0 t) = fun _ => 1 := funext hc
  rw [h1, hc θ, deriv_const]
  constructor <;> intro h <;> linarith

/-- Part (b): for continuous L-periodic F and ω ≠ 0 there is exactly one differentiable L-periodic P with
P + ωP′ = −2F². -/
theorem gauge_exists_unique {ω L : ℝ} {F : ℝ → ℝ} (hω : ω ≠ 0) (hL : 0 < L) (hF : Continuous F)
    (hFp : Function.Periodic F L) :
    ∃! P : ℝ → ℝ, Differentiable ℝ P ∧ Function.Periodic P L ∧
      ∀ θ, P θ + ω * deriv P θ = -2 * F θ ^ 2 := by
  have hR : Continuous fun θ => -2 * F θ ^ 2 := continuous_const.mul (hF.pow 2)
  have hRp : Function.Periodic (fun θ => -2 * F θ ^ 2) L := fun θ => by simp only [hFp θ]
  refine ⟨Psol ω L (fun θ => -2 * F θ ^ 2),
    ⟨fun θ => (hasDerivAt_Psol hω hL.ne' hR hRp θ).differentiableAt, Psol_periodic hRp,
      Psol_solves hω hL.ne' hR hRp⟩, ?_⟩
  rintro Q ⟨hQd, hQp, hQR⟩
  exact solution_unique hω hL.ne' hQd (fun θ => (hasDerivAt_Psol hω hL.ne' hR hRp θ).differentiableAt) hQp
    (Psol_periodic hRp) hQR (Psol_solves hω hL.ne' hR hRp)

/-- Part (b), harmonic by harmonic, for the gauge P: (1 + iν_nω)c_n(P) = c_n(−2F²), ν_n = 2πn/L. -/
theorem gauge_harmonics {ω L : ℝ} {F : ℝ → ℝ} (hω : ω ≠ 0) (hL : 0 < L) (hF : Continuous F)
    (hFp : Function.Periodic F L) (n : ℤ) :
    fourierCoeffOn hL (fun θ => (Psol ω L (fun θ => -2 * F θ ^ 2) θ : ℂ)) n =
      fourierCoeffOn hL (fun θ => ((-2 * F θ ^ 2 : ℝ) : ℂ)) n /
        (1 + Complex.I * (2 * π * n / L : ℝ) * ω) := by
  have hR : Continuous fun θ => -2 * F θ ^ 2 := continuous_const.mul (hF.pow 2)
  have hRp : Function.Periodic (fun θ => -2 * F θ ^ 2) L := fun θ => by simp only [hFp θ]
  have hd := hasDerivAt_Psol hω hL.ne' hR hRp
  have hPc : Continuous (Psol ω L (fun θ => -2 * F θ ^ 2)) :=
    continuous_iff_continuousAt.mpr fun θ => (hd θ).continuousAt
  refine fourier_solution hL (P' := fun θ => (((-2 * F θ ^ 2) - Psol ω L (fun θ => -2 * F θ ^ 2) θ) / ω : ℝ))
    (fun θ => (hd θ).ofReal_comp)
    (Complex.continuous_ofReal.comp ((hR.sub hPc).div_const ω)) ?_ ?_ n
  · have := Psol_periodic (ω := ω) hRp 0
    simp only [zero_add] at this
    exact_mod_cast this
  · intro θ
    have h := Psol_solves hω hL.ne' hR hRp θ
    rw [(hd θ).deriv] at h
    exact_mod_cast h

/-- GAMMA.md §4: with c = 1 at ξ = 0 and g₁ = F², the gauge P cancels the shift's change of c there. -/
theorem gauge_fixes_centre {ω L θ : ℝ} {F : ℝ → ℝ} (hω : ω ≠ 0) (hL : 0 < L) (hF : Continuous F)
    (hFp : Function.Periodic F L) {g : ℕ → ℝ} (hg : g 1 = F θ ^ 2) {c : ℝ → ℝ → ℝ}
    (hc : ∀ t, c 0 t = 1) :
    let P := Psol ω L (fun θ => -2 * F θ ^ 2)
    (∑' m, hco g m * (0 : ℝ) ^ (2 * m)) + (P θ + ω * deriv P θ) * c 0 θ +
      P θ * (0 * deriv (fun x => c x θ) 0 + ω * deriv (fun t => c 0 t) θ) = 0 := by
  intro P
  have hR : Continuous fun θ => -2 * F θ ^ 2 := continuous_const.mul (hF.pow 2)
  have hRp : Function.Periodic (fun θ => -2 * F θ ^ 2) L := fun θ => by simp only [hFp θ]
  rw [hser_zero, centre_cancel hc, Psol_solves hω hL.ne' hR hRp θ, hg]
  ring

/-! ## 4. Controls: false statements proved false -/

/-- For complex ω the factor 1 + iνω vanishes at ν = 1, ω = i: `one_add_I_ne_zero` needs ω real. -/
theorem control_complex_omega : ¬ ∀ (ν : ℝ) (ω : ℂ), (1 : ℂ) + Complex.I * ν * ω ≠ 0 := by
  intro h
  apply h 1 Complex.I
  simp [Complex.I_mul_I]

/-- Without the weight √s/√(s + ε) the shift is not e^(2τ)ξ⁻²(ξu′ − u): at u = id, T = ξ = 1 that
formula gives 0, and the derivative is 1. -/
theorem control_no_weight :
    ¬ HasDerivAt (fun ε => xiOf 1 (sOf 1 1 + ε)) (Real.exp (2 * tauOf 1) / 1 ^ 2 * (1 * 1 - 1)) 0 := by
  intro h
  have := h.unique (hasDerivAt_xiOf (T := 1) (ξ := 1) one_pos one_pos)
  norm_num at this

/-- The unshifted index, a_k = 2k·d_k, is false: for y = ξ³ the two sides differ at ξ = 1/2. -/
theorem control_aco_index :
    ¬ ∀ (d : ℕ → ℝ) (x : ℝ), |x| < 1 →
      x * deriv (yser d) x - yser d x = x ^ 2 * ∑' k : ℕ, 2 * (k : ℝ) * d k * x ^ (2 * k + 1) := by
  intro h
  set d : ℕ → ℝ := fun j => if j = 1 then 1 else 0 with hd
  have hs : Summable fun j : ℕ => (2 * (j : ℝ) + 1) * |d j| * 1 ^ (2 * j + 1) := by
    apply summable_of_ne_finset_zero (s := {1})
    intro j hj
    simp at hj
    simp [hd, hj]
  have hx : |(1 / 2 : ℝ)| < 1 := by rw [abs_of_pos (by norm_num)]; norm_num
  have h1 := h d (1 / 2) hx
  rw [y_shift_series hs hx] at h1
  have e1 : ∑' k, aco d k * (1 / 2 : ℝ) ^ (2 * k + 1) = 1 := by
    rw [tsum_eq_single 0]
    · norm_num [aco, hd]
    · intro k hk
      simp [aco, hd, hk]
  have e2 : ∑' k : ℕ, 2 * (k : ℝ) * d k * (1 / 2 : ℝ) ^ (2 * k + 1) = 1 / 4 := by
    rw [tsum_eq_single 1]
    · norm_num [hd]
    · intro k hk
      simp [hd, hk]
  rw [e1, e2] at h1
  norm_num at h1

/-- Dropping ωP′, P = −2F² is not a solution: F = cos, ω = 1, θ = π/4, where P′ = 2. -/
theorem control_drop_omega :
    ¬ ∀ θ : ℝ, -2 * cos θ ^ 2 + 1 * deriv (fun t => -2 * cos t ^ 2) θ = -2 * cos θ ^ 2 := by
  intro h
  have hd : HasDerivAt (fun t => -2 * cos t ^ 2) (-2 * (2 * cos (π / 4) * -sin (π / 4))) (π / 4) := by
    convert ((hasDerivAt_cos (π / 4)).pow 2).const_mul (-2) using 1
    norm_num
  have h1 := h (π / 4)
  rw [hd.deriv, cos_pi_div_four, sin_pi_div_four] at h1
  norm_num at h1

/-- Uniqueness needs periodicity: 0 and e^(−θ) both solve P + P′ = 0. -/
theorem control_no_periodic :
    ¬ ∀ P Q : ℝ → ℝ, Differentiable ℝ P → Differentiable ℝ Q → (∀ θ, P θ + 1 * deriv P θ = 0) →
      (∀ θ, Q θ + 1 * deriv Q θ = 0) → P = Q := by
  intro h
  have hQ : ∀ θ, HasDerivAt (fun t => Real.exp (-t)) (-Real.exp (-θ)) θ := by
    intro θ
    simpa using (hasDerivAt_neg θ).exp
  have := h (fun _ : ℝ => (0 : ℝ)) (fun t => Real.exp (-t)) (differentiable_const (0 : ℝ))
    (fun θ => (hQ θ).differentiableAt) (fun θ => by simp) (fun θ => by rw [(hQ θ).deriv]; ring)
  have h0 := congrFun this 0
  simp at h0

/-- The opposite sign, P + ωP′ = h₀, does not cancel the centre value: P = 1, ω = 0, h₀ = 1, c = 1. -/
theorem control_gauge_sign :
    ¬ ∀ (P : ℝ → ℝ) (ω θ h0 : ℝ), P θ + ω * deriv P θ = h0 →
      h0 + (P θ + ω * deriv P θ) * (fun (_ _ : ℝ) => (1 : ℝ)) 0 θ +
        P θ * (0 * deriv (fun x => (fun (_ _ : ℝ) => (1 : ℝ)) x θ) 0 +
          ω * deriv (fun t => (fun (_ _ : ℝ) => (1 : ℝ)) 0 t) θ) = 0 := by
  intro h
  have := h (fun _ => 1) 0 0 1 (by simp)
  norm_num at this

end DSS.Lambda2Mode
