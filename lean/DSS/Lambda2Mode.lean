import Mathlib

/-!
# The λ = 2 mode of GAMMA.md §4 (#1135, FORMAL.md row 10)

Part (a): the s-shift of the inner series and its coefficients a_k = 2(k+1)d_(k+1), h_m = 2(m+1)g_(m+1).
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

end DSS.Lambda2Mode
