import DSS

/-!
#1135: 52 mutated statements under the proof scripts of the true ones in `DSS/Proposition2.lean` (rows 2–5 of
proof/FORMAL.md; the controls and their helpers `ND_one` and `T_one` are not copied). This file must NOT compile.
From `lean/`:

    lake env lean review/MustFail1135c.lean      -- exit 1, with 61 errors (a script can fail at several steps)

It shows that those proof scripts do not close a false goal. Each mutated statement is false at the point its
docstring names; δₖ is the sequence that is 1 at k and 0 elsewhere. Made by the scratch script
`mkmustfail1135c.py`, which copies each true theorem and changes only its statement.
-/

namespace DSS.Proposition2

open Complex Set Filter Topology Finset

noncomputable section

/-- Off the poles when Re z ≠ 0: false at z = −1, k = 1. -/
theorem wrong_not_pole_of_im {z : ℂ} (h : z.re ≠ 0) : ∀ k : ℕ, z ≠ -k := by
  intro k hk; apply h; rw [hk]; simp

/-- Off the poles when Re z ≥ 0: false at z = 0, k = 0. -/
theorem wrong_not_pole_of_re {z : ℂ} (h : 0 ≤ z.re) : ∀ k : ℕ, z ≠ -k := by
  intro k hk; rw [hk] at h; simp at h; linarith [(k.cast_nonneg : (0 : ℝ) ≤ k)]

/-- Row 2 for even μ: false at μ = 0, n = 2, where s + 1 − n/2 = 0 is a pole. -/
theorem wrong_Cns_ne_zero (n : ℕ) (w : ℝ) (hw : w ≠ 0) (μ : ℤ) (hμ : Even μ) :
    let s : ℂ := ((μ * w : ℝ) : ℂ) * I
    (∀ k : ℕ, ((n : ℂ) + 1) / 2 ≠ -k) ∧ (∀ k : ℕ, s + 1 - n / 2 ≠ -k) ∧
      (∀ k : ℕ, (1 + s) / 2 ≠ -k) ∧ (∀ k : ℕ, (2 + s) / 2 ≠ -k) ∧ Cns n s ≠ 0 := by
  intro s
  have hμ0 : (μ : ℝ) ≠ 0 := by
    have : μ ≠ 0 := by rintro rfl; simp at hμ
    exact_mod_cast this
  have him : (μ : ℝ) * w ≠ 0 := mul_ne_zero hμ0 hw
  have h1 : ∀ k : ℕ, ((n : ℂ) + 1) / 2 ≠ -k := not_pole_of_re (by simp; positivity)
  have h2 : ∀ k : ℕ, s + 1 - n / 2 ≠ -k := not_pole_of_im (by simp [s, him])
  have h3 : ∀ k : ℕ, (1 + s) / 2 ≠ -k := not_pole_of_im (by simp [s, him])
  have h4 : ∀ k : ℕ, (2 + s) / 2 ≠ -k := not_pole_of_im (by simp [s, him])
  refine ⟨h1, h2, h3, h4, ?_⟩
  unfold Cns
  exact div_ne_zero (mul_ne_zero (Gamma_ne_zero h1) (Gamma_ne_zero h2))
    (mul_ne_zero (Gamma_ne_zero h3) (Gamma_ne_zero h4))

/-- The derivative of t ↦ t as 2: false, it is 1. -/
theorem wrong_hasDerivAt_ofReal (x : ℝ) : HasDerivAt (fun t : ℝ => (t : ℂ)) 2 x := by
  simpa using (hasDerivAt_id x).ofReal_comp

/-- Row 3 with 1 − s x²: false at n = 1, s = −1, p = x/2, m = −x/2, x = 1/2 (0 vs −1/4). -/
theorem wrong_reduction (n : ℕ) (s : ℂ) (hs : s ≠ n - 1) (p m p' m' : ℝ → ℂ)
    (hp : ∀ x ∈ Ioo (0 : ℝ) 1, HasDerivAt p (p' x) x) (hm : ∀ x ∈ Ioo (0 : ℝ) 1, HasDerivAt m (m' x) x)
    (hdiff : ∀ x ∈ Ioo (0 : ℝ) 1, ((n : ℂ) - 1) * (p x + m x) =
      (x : ℂ) ^ 2 * (p' x - m' x) - x * (p' x + m' x) + s * x * (p x - m x))
    (hsum : ∀ x ∈ Ioo (0 : ℝ) 1, (x : ℂ) * (p' x - m' x) - (p x - m x) =
      (x : ℂ) ^ 2 * (p' x + m' x) + s * x * (p x + m x)) (x : ℝ) (hx : x ∈ Ioo (0 : ℝ) 1) :
    Lop n s (fun t => p t - m t) x = 0 ∧
      p x + m x = ((x : ℂ) * (1 - (x : ℂ) ^ 2) * deriv (fun t => p t - m t) x - (1 - s * (x : ℂ) ^ 2) *
        (p x - m x)) / ((x : ℂ) * (s - n + 1)) := by
  set y : ℝ → ℂ := fun t => p t - m t with hy
  have hD : ∀ t ∈ Ioo (0 : ℝ) 1, ((t : ℂ) ^ 3 - t) ≠ 0 := by
    intro t ht h
    have : (t : ℝ) ^ 3 - t = 0 := by exact_mod_cast h
    nlinarith [ht.1, ht.2, mul_pos ht.1 ht.1]
  have hdy : ∀ t ∈ Ioo (0 : ℝ) 1, deriv y t = p' t - m' t := fun t ht => ((hp t ht).sub (hm t ht)).deriv
  -- (x³ − x) y' = x(n−1−s)(p+m) − (1+sx²) y
  have step1 : ∀ t ∈ Ioo (0 : ℝ) 1, ((t : ℂ) ^ 3 - t) * (p' t - m' t) =
      (t : ℂ) * (n - 1 - s) * (p t + m t) - (1 + s * (t : ℂ) ^ 2) * (p t - m t) := by
    intro t ht; linear_combination (-(t : ℂ)) * hdiff t ht - hsum t ht
  set g : ℝ → ℂ := fun t => ((t : ℂ) * (n - 1 - s) * (p t + m t) - (1 + s * (t : ℂ) ^ 2) * (p t - m t)) /
    ((t : ℂ) ^ 3 - t) with hg
  have hyg : deriv y =ᶠ[𝓝 x] g := by
    filter_upwards [Ioo_mem_nhds hx.1 hx.2] with t ht
    rw [hdy t ht, hg]; dsimp only
    rw [eq_div_iff (hD t ht), mul_comm]; exact step1 t ht
  have hX := hasDerivAt_ofReal x
  have hN : HasDerivAt (fun t : ℝ => (t : ℂ) * (n - 1 - s) * (p t + m t) - (1 + s * (t : ℂ) ^ 2) * (p t - m t))
      ((n - 1 - s) * (p x + m x) + (x : ℂ) * (n - 1 - s) * (p' x + m' x) - 2 * s * x * (p x - m x) -
        (1 + s * (x : ℂ) ^ 2) * (p' x - m' x)) x := by
    have := ((hX.mul_const ((n : ℂ) - 1 - s)).mul ((hp x hx).add (hm x hx))).sub
      (((hX.pow 2).const_mul s).const_add 1 |>.mul ((hp x hx).sub (hm x hx)))
    convert this using 1
    simp only [Pi.add_apply, Pi.sub_apply, Pi.pow_apply]; push_cast; ring
  have hDd : HasDerivAt (fun t : ℝ => (t : ℂ) ^ 3 - t) (3 * (x : ℂ) ^ 2 - 1) x := by
    convert (hX.pow 3).sub hX using 1; push_cast; ring
  have hgd := hN.div hDd (hD x hx)
  have h2 : deriv (deriv y) x = _ := (hgd.congr_of_eventuallyEq hyg).deriv
  have E1 := hdiff x hx
  have E2 := hsum x hx
  have S1 := step1 x hx
  have hDx := hD x hx
  have hx0 : (x : ℂ) ≠ 0 := by exact_mod_cast hx.1.ne'
  refine ⟨?_, ?_⟩
  · unfold Lop
    rw [h2, hdy x hx]
    simp only [hy]
    -- G (x³ − x) = N' − (3x² − 1) y'
    set G := ((((n : ℂ) - 1 - s) * (p x + m x) + (x : ℂ) * (n - 1 - s) * (p' x + m' x) - 2 * s * x * (p x - m x)
      - (1 + s * (x : ℂ) ^ 2) * (p' x - m' x)) * ((x : ℂ) ^ 3 - x) -
      ((x : ℂ) * (n - 1 - s) * (p x + m x) - (1 + s * (x : ℂ) ^ 2) * (p x - m x)) * (3 * (x : ℂ) ^ 2 - 1)) /
      ((x : ℂ) ^ 3 - x) ^ 2 with hG
    have hK : G * ((x : ℂ) ^ 3 - x) = ((n : ℂ) - 1 - s) * (p x + m x) + (x : ℂ) * (n - 1 - s) * (p' x + m' x)
        - 2 * s * x * (p x - m x) - (1 + s * (x : ℂ) ^ 2) * (p' x - m' x)
        - (3 * (x : ℂ) ^ 2 - 1) * (p' x - m' x) := by
      rw [hG, div_mul_eq_mul_div, div_eq_iff (pow_ne_zero 2 hDx), ← S1]; ring
    linear_combination (-(x : ℂ)) * hK + (s * x - x) * E1 + ((n : ℂ) - 2) * E2
  · rw [hdy x hx, eq_div_iff (mul_ne_zero hx0 (by intro h; apply hs; linear_combination h))]
    linear_combination S1

/-- t² < 1/2: false at t = 9/10. -/
theorem wrong_sq_mem {t : ℝ} (ht : t ∈ Ioo (0 : ℝ) 1) : t ^ 2 ∈ Ioo (0 : ℝ) (1 / 2) :=
  ⟨pow_pos ht.1 2, by nlinarith [ht.1, ht.2]⟩

/-- Row 3's factor 4x³ as 2x³: false at n = 0, s = 0, w = 1, x = 1/2, where Lop(x) = −2x³ and ab = 1/2. -/
theorem wrong_Lop_gauss (n : ℕ) (s : ℂ) (w w1 w2 : ℝ → ℂ) (hw : ∀ z ∈ Ioo (0 : ℝ) 1, HasDerivAt w (w1 z) z)
    (hw1 : ∀ z ∈ Ioo (0 : ℝ) 1, HasDerivAt w1 (w2 z) z) (x : ℝ) (hx : x ∈ Ioo (0 : ℝ) 1) :
    Lop n s (fun t => (t : ℂ) * w (t ^ 2)) x = 2 * (x : ℂ) ^ 3 *
      gaussOp ((1 + s) / 2) ((2 + s) / 2) (((n : ℂ) + 1) / 2) ((x : ℂ) ^ 2) (w (x ^ 2)) (w1 (x ^ 2))
        (w2 (x ^ 2)) := by
  have hX := hasDerivAt_ofReal
  have hW : ∀ t ∈ Ioo (0 : ℝ) 1,
      HasDerivAt (fun t : ℝ => w (t ^ 2)) (((2 * t : ℝ) : ℂ) * w1 (t ^ 2)) t := by
    intro t ht
    have h2 : HasDerivAt (fun t : ℝ => t ^ 2) (2 * t) t := by simpa using hasDerivAt_pow 2 t
    have := HasDerivAt.scomp (h := fun u : ℝ => u ^ 2) t (hw _ (sq_mem ht)) h2
    rw [Complex.real_smul] at this
    exact this
  have hW1 : ∀ t ∈ Ioo (0 : ℝ) 1,
      HasDerivAt (fun t : ℝ => w1 (t ^ 2)) (((2 * t : ℝ) : ℂ) * w2 (t ^ 2)) t := by
    intro t ht
    have h2 : HasDerivAt (fun t : ℝ => t ^ 2) (2 * t) t := by simpa using hasDerivAt_pow 2 t
    have := HasDerivAt.scomp (h := fun u : ℝ => u ^ 2) t (hw1 _ (sq_mem ht)) h2
    rw [Complex.real_smul] at this
    exact this
  have hy : ∀ t ∈ Ioo (0 : ℝ) 1, HasDerivAt (fun t : ℝ => (t : ℂ) * w (t ^ 2))
      (w (t ^ 2) + 2 * (t : ℂ) ^ 2 * w1 (t ^ 2)) t := by
    intro t ht
    convert (hX t).mul (hW t ht) using 1; push_cast; ring
  have hev : deriv (fun t : ℝ => (t : ℂ) * w (t ^ 2)) =ᶠ[𝓝 x]
      fun t => w (t ^ 2) + 2 * (t : ℂ) ^ 2 * w1 (t ^ 2) := by
    filter_upwards [Ioo_mem_nhds hx.1 hx.2] with t ht using (hy t ht).deriv
  have hd2 : HasDerivAt (fun t : ℝ => w (t ^ 2) + 2 * (t : ℂ) ^ 2 * w1 (t ^ 2))
      (6 * (x : ℂ) * w1 (x ^ 2) + 4 * (x : ℂ) ^ 3 * w2 (x ^ 2)) x := by
    convert (hW x hx).add ((((hX x).pow 2).const_mul 2).mul (hW1 x hx)) using 1
    simp only [Pi.pow_apply]; push_cast; ring
  unfold Lop gaussOp
  rw [(hd2.congr_of_eventuallyEq hev).deriv, (hy x hx).deriv]
  push_cast; ring

/-- ND with c − 1: false at a = b = c = 1. -/
theorem wrong_ND.succ {a b c : ℂ} (h : ND a b c) : ND (a + 1) (b + 1) (c - 1) := by
  intro k
  obtain ⟨h1, h2, h3⟩ := h (k + 1)
  push_cast at h1 h2 h3
  refine ⟨fun e => h1 ?_, fun e => h2 ?_, fun e => h3 ?_⟩ <;> linear_combination e

/-- The series with z^(k+1): false at z = 0, where ₂F₁ = 1 and the sum is 0. -/
theorem wrong_F_eq_tsum (a b c z : ℂ) : ₂F₁ a b c z = ∑' k, T a b c k * z ^ (k + 1) := by
  rw [ordinaryHypergeometric, ordinaryHypergeometric_sum_eq]; rfl

/-- T₀ = 0: false, T₀ = 1. -/
theorem wrong_T_zero (a b c : ℂ) : T a b c 0 = 0 := by simp [T, ordinaryHypergeometricCoefficient]

/-- The shift with ab·c: false at a = b = 1, c = 2, k = 0 (1/2 vs 2). -/
theorem wrong_T_succ (a b c : ℂ) (k : ℕ) :
    ((k : ℂ) + 1) * T a b c (k + 1) = a * b * c * T (a + 1) (b + 1) (c + 1) k := by
  simp only [T, ordinaryHypergeometricCoefficient, ascPochhammer_succ_left, Polynomial.eval_mul,
    Polynomial.eval_X, Polynomial.eval_comp, Polynomial.eval_add, Polynomial.eval_one, Nat.factorial_succ]
  push_cast
  have hk : (k : ℂ) + 1 ≠ 0 := by exact_mod_cast k.succ_ne_zero
  rw [mul_inv, mul_inv]
  field_simp

/-- The recursion with c + k ≠ 1: false at a = b = 1, c = k = 0 (0 vs 1). -/
theorem wrong_T_rec (a b c : ℂ) (k : ℕ) (hc : c + k ≠ 1) :
    ((k : ℂ) + 1) * (c + k) * T a b c (k + 1) = (a + k) * (b + k) * T a b c k := by
  simp only [T, ordinaryHypergeometricCoefficient, ascPochhammer_succ_eval, Nat.factorial_succ]
  push_cast
  have hk : (k : ℂ) + 1 ≠ 0 := by exact_mod_cast k.succ_ne_zero
  rw [mul_inv, mul_inv]
  field_simp

/-- Summable at r = 1: false at a = b = c = 1 (every term is 1). -/
theorem wrong_summable_T {a b c : ℂ} (h : ND a b c) {r : ℝ} (hr0 : 0 ≤ r) (hr : r ≤ 1) :
    Summable fun k => ‖T a b c k‖ * r ^ k := by
  have hrad := ordinaryHypergeometricSeries_radius_eq_one (𝔸 := ℂ) a b c h
  set q : NNReal := ⟨r, hr0⟩ with hq
  have hr' : (q : ENNReal) < (ordinaryHypergeometricSeries ℂ a b c).radius := by
    rw [hrad, ENNReal.coe_lt_one_iff, ← NNReal.coe_lt_coe]; exact hr
  have := (ordinaryHypergeometricSeries ℂ a b c).summable_norm_mul_pow hr'
  refine this.congr fun k => ?_
  rw [ordinaryHypergeometricSeries, FormalMultilinearSeries.ofScalars_norm]; rfl

/-- The derivative series with k for k + 1: false at t = δ₂ (the series w²), z = 1/2 (1 vs 1/2). -/
theorem wrong_hasDerivAt_series (t : ℕ → ℂ)
    (ht : ∀ r : ℝ, 0 ≤ r → r < 1 → Summable fun k : ℕ => ‖((k : ℂ) + 1) * t (k + 1)‖ * r ^ k)
    {z : ℂ}
    (hz : ‖z‖ < 1) :
    HasDerivAt (fun w => ∑' k, t k * w ^ k) (∑' k : ℕ, (k : ℂ) * t (k + 1) * z ^ k) z := by
  set r : ℝ := (‖z‖ + 1) / 2 with hr
  have hr0' : 0 < r := by positivity
  have hr0 : 0 ≤ r := hr0'.le
  have hr1 : r < 1 := by rw [hr]; linarith
  have hzr : ‖z‖ < r := by rw [hr]; linarith
  set u : ℕ → ℝ := fun n => ‖t n‖ * n * r ^ (n - 1) with hu
  have hus : Summable u := by
    refine (summable_nat_add_iff 1).1 ((ht r hr0 hr1).congr fun k => ?_)
    simp only [hu, norm_mul, Nat.add_sub_cancel]
    rw [show ((k : ℂ) + 1) = ((k + 1 : ℕ) : ℂ) by push_cast; ring, Complex.norm_natCast]
    ring
  have hg : ∀ n (y : ℂ), y ∈ Metric.ball (0 : ℂ) r →
      HasDerivAt (fun w => t n * w ^ n) (t n * (n * y ^ (n - 1))) y :=
    fun n y _ => (hasDerivAt_pow n y).const_mul (t n)
  have hg' : ∀ n (y : ℂ), y ∈ Metric.ball (0 : ℂ) r → ‖t n * (n * y ^ (n - 1))‖ ≤ u n := by
    intro n y hy
    rw [mem_ball_zero_iff] at hy
    simp only [hu, norm_mul, norm_pow, Complex.norm_natCast]
    rw [mul_assoc]
    gcongr
  have h0 : Summable fun n => t n * (0 : ℂ) ^ n := by
    refine summable_of_ne_finset_zero (s := range 1) fun n hn => ?_
    simp only [Finset.mem_range, Nat.lt_one_iff] at hn
    simp [zero_pow hn]
  have hD := hasDerivAt_tsum_of_isPreconnected hus Metric.isOpen_ball (convex_ball 0 r).isPreconnected
    hg hg' (Metric.mem_ball_self hr0') h0 (mem_ball_zero_iff.2 hzr)
  have hS : Summable fun n => t n * (n * z ^ (n - 1)) :=
    Summable.of_norm_bounded hus fun n => hg' n z (mem_ball_zero_iff.2 hzr)
  convert hD using 1
  rw [hS.tsum_eq_zero_add]
  simp only [Nat.cast_zero, zero_mul, mul_zero, zero_add, Nat.add_sub_cancel]
  push_cast
  congr 1; funext k; ring

/-- Row 4 with c for c + 1: false at a = b = c = 1, z = 1/2 (4 vs 12). -/
theorem wrong_hasDerivAt_F {a b c : ℂ} (h : ND a b c) {z : ℂ} (hz : ‖z‖ < 1) :
    HasDerivAt (₂F₁ a b c) (a * b / c * ₂F₁ (a + 1) (b + 1) c z) z := by
  have hf : ₂F₁ a b c = fun w => ∑' k, T a b c k * w ^ k := funext (F_eq_tsum a b c)
  rw [hf]
  have hD := hasDerivAt_series (T a b c) (fun r hr0 hr1 => by
      refine ((summable_T h.succ hr0 hr1).mul_left ‖a * b / c‖).congr fun k => ?_
      rw [T_succ, norm_mul (a * b / c)]; ring) hz
  convert hD using 1
  rw [F_eq_tsum, ← tsum_mul_left]
  congr 1; funext k; rw [T_succ]; ring

/-- The series at ‖z‖ = 1: false at a = b = c = 1, z = 1 (terms 1). -/
theorem wrong_hasSum_F {a b c : ℂ} (h : ND a b c) {z : ℂ} (hz : ‖z‖ ≤ 1) :
    HasSum (fun k => T a b c k * z ^ k) (₂F₁ a b c z) := by
  rw [F_eq_tsum]
  exact (Summable.of_norm_bounded (summable_T h (norm_nonneg z) hz)
    fun k => by rw [norm_mul, norm_pow]).hasSum

/-- The shifted sum as S: false at f = δ₀, z = 0, S = 1 (the shifted sum is 0). -/
theorem wrong_hasSum_sh {f : ℕ → ℂ} {S z : ℂ} (h : HasSum (fun k => f k * z ^ k) S) :
    HasSum (fun k => sh f k * z ^ k) S := by
  rw [← hasSum_nat_add_iff' 1]
  simp only [Finset.range_one, Finset.sum_singleton, sh, zero_mul, sub_zero]
  convert h.mul_left z using 1
  funext k; ring

/-- Gauss's operator on ₂F₁ as 1: false at a = b = c = 1, z = 0, where it is 0. -/
theorem wrong_gauss_F {a b c : ℂ} (h : ND a b c) {z : ℂ} (hz : ‖z‖ < 1) :
    gaussOp a b c z (₂F₁ a b c z) (a * b / c * ₂F₁ (a + 1) (b + 1) (c + 1) z)
      (a * b / c * ((a + 1) * (b + 1) / (c + 1) * ₂F₁ (a + 1 + 1) (b + 1 + 1) (c + 1 + 1) z)) = 1 := by
  set F := ₂F₁ a b c z
  set F1 := a * b / c * ₂F₁ (a + 1) (b + 1) (c + 1) z
  set F2 := a * b / c * ((a + 1) * (b + 1) / (c + 1) * ₂F₁ (a + 1 + 1) (b + 1 + 1) (c + 1 + 1) z)
  have hF := hasSum_F h hz
  have hF1 : HasSum (fun k : ℕ => ((k : ℂ) + 1) * T a b c (k + 1) * z ^ k) F1 := by
    convert (hasSum_F h.succ hz).mul_left (a * b / c) using 1
    funext k; rw [T_succ]; ring
  have hF2 : HasSum (fun k : ℕ => ((k : ℂ) + 1) * ((k : ℂ) + 1 + 1) * T a b c (k + 1 + 1) * z ^ k) F2 := by
    convert ((hasSum_F h.succ.succ hz).mul_left ((a + 1) * (b + 1) / (c + 1))).mul_left (a * b / c) using 1
    funext k
    have e1 := T_succ a b c (k + 1)
    have e2 := T_succ (a + 1) (b + 1) (c + 1) k
    push_cast at e1
    linear_combination z ^ k * (((k : ℂ) + 1) * e1 + a * b / c * e2)
  set A : ℕ → ℂ := fun k => c * (((k : ℂ) + 1) * T a b c (k + 1)) - a * b * T a b c k
  set B : ℕ → ℂ := fun k => ((k : ℂ) + 1) * ((k : ℂ) + 1 + 1) * T a b c (k + 1 + 1) -
    (a + b + 1) * (((k : ℂ) + 1) * T a b c (k + 1))
  set C : ℕ → ℂ := fun k => -(((k : ℂ) + 1) * ((k : ℂ) + 1 + 1) * T a b c (k + 1 + 1))
  have hA : HasSum (fun k => A k * z ^ k) (c * F1 - a * b * F) := by
    convert (hF1.mul_left c).sub (hF.mul_left (a * b)) using 1; funext k; simp only [A]; ring
  have hB : HasSum (fun k => B k * z ^ k) (F2 - (a + b + 1) * F1) := by
    convert hF2.sub (hF1.mul_left (a + b + 1)) using 1; funext k; simp only [B]; ring
  have hC : HasSum (fun k => C k * z ^ k) (-F2) := by
    convert hF2.neg using 1; funext k; simp only [C]; ring
  have hall := (hA.add (hasSum_sh hB)).add (hasSum_sh (hasSum_sh hC))
  have hz0 : ∀ k : ℕ, A k * z ^ k + sh B k * z ^ k + sh (sh C) k * z ^ k = 0 := by
    have hc : ∀ k : ℕ, c + k ≠ 0 := fun k e => (h k).2.2 (by linear_combination e)
    intro k
    rcases k with _ | _ | j
    · have e := T_rec a b c 0 (hc 0)
      simp only [sh, A, Nat.cast_zero] at e ⊢
      linear_combination z ^ 0 * e
    · have e := T_rec a b c 1 (hc 1)
      simp only [sh, A, B, Nat.cast_zero, Nat.cast_one] at e ⊢
      linear_combination z ^ (0 + 1) * e
    · have e := T_rec a b c (j + 2) (hc (j + 2))
      simp only [sh, A, B, C] at e ⊢
      push_cast at e ⊢
      linear_combination z ^ (j + 1 + 1) * e
  have hzero : c * F1 - a * b * F + z * (F2 - (a + b + 1) * F1) + z * (z * -F2) = 0 :=
    hall.unique (by simp [hz0])
  unfold gaussOp
  linear_combination hzero

/-- ND with κ = n/2: false at n = 0, s = I (κ = 0). -/
theorem wrong_ND_abk (n : ℕ) {s : ℂ} (hs : s.im ≠ 0) : ND ((1 + s) / 2) ((2 + s) / 2) ((n : ℂ) / 2) := by
  intro k
  refine ⟨fun e => hs ?_, fun e => hs ?_, fun e => ?_⟩
  · have := congrArg Complex.im e; simp at this; linarith
  · have := congrArg Complex.im e; simp at this; linarith
  · have := congrArg Complex.re e; simp at this
    linarith [(k.cast_nonneg : (0 : ℝ) ≤ k), (n.cast_nonneg : (0 : ℝ) ≤ n)]

/-- Row 4's equation as 1: false at n = 0, s = I, x = 1/2, where it is 0. -/
theorem wrong_y_solves (n : ℕ) {s : ℂ} (hs : s.im ≠ 0) (x : ℝ) (hx : x ∈ Ioo (0 : ℝ) 1) :
    Lop n s (fun t => (t : ℂ) * ₂F₁ ((1 + s) / 2) ((2 + s) / 2) (((n : ℂ) + 1) / 2) ((t : ℂ) ^ 2)) x = 1 := by
  set a := (1 + s) / 2
  set b := (2 + s) / 2
  set c := ((n : ℂ) + 1) / 2
  have h := ND_abk n hs
  have hn : ∀ z ∈ Ioo (0 : ℝ) 1, ‖(z : ℂ)‖ < 1 := fun z hz => by
    rw [Complex.norm_real, Real.norm_eq_abs, abs_of_pos hz.1]; exact hz.2
  have hw : ∀ z ∈ Ioo (0 : ℝ) 1, HasDerivAt (fun z : ℝ => ₂F₁ a b c (z : ℂ))
      (a * b / c * ₂F₁ (a + 1) (b + 1) (c + 1) (z : ℂ)) z :=
    fun z hz => (hasDerivAt_F h (hn z hz)).comp_ofReal
  have hw1 : ∀ z ∈ Ioo (0 : ℝ) 1,
      HasDerivAt (fun z : ℝ => a * b / c * ₂F₁ (a + 1) (b + 1) (c + 1) (z : ℂ))
      (a * b / c * ((a + 1) * (b + 1) / (c + 1) * ₂F₁ (a + 1 + 1) (b + 1 + 1) (c + 1 + 1) (z : ℂ))) z :=
    fun z hz => ((hasDerivAt_F h.succ (hn z hz)).const_mul (a * b / c)).comp_ofReal
  have hL := Lop_gauss n s _ _ _ hw hw1 x hx
  have hg := gauss_F h (hn _ (sq_mem hx))
  simp only [Complex.ofReal_pow] at hL hg
  rw [hL, hg, mul_zero]

/-- The derivative series with ab for ab/c: false at a = b = 1, c = 2, z = 0 (1/2 vs 1). -/
theorem wrong_hasSum_F1 {a b c : ℂ} (h : ND a b c) {z : ℂ} (hz : ‖z‖ < 1) :
    HasSum (fun k : ℕ => ((k : ℂ) + 1) * T a b c (k + 1) * z ^ k)
      (a * b * ₂F₁ (a + 1) (b + 1) (c + 1) z) := by
  convert (hasSum_F h.succ hz).mul_left (a * b / c) using 1
  funext k; rw [T_succ]; ring

/-- ND σ 1 1 for Re σ ≥ 0: false at σ = 0. -/
theorem wrong_ND_re {σ : ℂ} (hσ : 0 ≤ σ.re) : ND σ 1 1 := by
  intro k
  have h1 : (k : ℂ) ≠ -1 := fun e => by
    have := congrArg Complex.re e; simp at this; linarith [(k.cast_nonneg : (0 : ℝ) ≤ k)]
  refine ⟨fun e => ?_, h1, h1⟩
  have := congrArg Complex.re e; simp at this; linarith [(k.cast_nonneg : (0 : ℝ) ≤ k)]

/-- The binomial step with σ + k + 1: false at σ = 1, k = 0 (1 vs 2). -/
theorem wrong_E_succ {σ : ℂ} (h : ND σ 1 1) (k : ℕ) :
    ((k : ℂ) + 1) * T σ 1 1 (k + 1) = (σ + k + 1) * T σ 1 1 k := by
  have hc : (1 : ℂ) + k ≠ 0 := fun e => (h k).2.2 (by linear_combination e)
  have e := T_rec σ 1 1 k hc
  apply mul_left_cancel₀ hc
  linear_combination e

/-- The binomial equation without σ: false at σ = 2, z = 0 (2 vs 1). -/
theorem wrong_binom_ode {σ : ℂ} (h : ND σ 1 1) {z : ℂ} (hz : ‖z‖ < 1) :
    (1 - z) * (σ * 1 / 1 * ₂F₁ (σ + 1) (1 + 1) (1 + 1) z) = ₂F₁ σ 1 1 z := by
  have h1 := hasSum_F1 h hz
  have h0 := hasSum_F h hz
  have hall := (h1.sub (hasSum_sh (f := fun k : ℕ => ((k : ℂ) + 1) * T σ 1 1 (k + 1)) h1)).sub (h0.mul_left σ)
  have hc : ∀ k : ℕ, ((k : ℂ) + 1) * T σ 1 1 (k + 1) * z ^ k -
      sh (fun k : ℕ => ((k : ℂ) + 1) * T σ 1 1 (k + 1)) k * z ^ k - σ * (T σ 1 1 k * z ^ k) = 0 := by
    intro k
    rcases k with _ | j
    · have e := E_succ h 0
      simp only [sh, Nat.cast_zero] at e ⊢
      linear_combination z ^ 0 * e
    · have e := E_succ h (j + 1)
      simp only [sh] at e ⊢
      push_cast at e ⊢
      linear_combination z ^ (j + 1) * e
  have := hall.unique (by simp only [hc]; exact hasSum_zero)
  linear_combination this

/-- The binomial series on (−1, 2): false at σ = 1, t = 3/2, where Mathlib's ₂F₁ is 0 (the series diverges). -/
theorem wrong_binom {σ : ℂ} (h : ND σ 1 1) {t : ℝ} (ht : t ∈ Ioo (-1 : ℝ) 2) :
    (1 - (t : ℂ)) ^ σ * ₂F₁ σ 1 1 (t : ℂ) = 1 := by
  set g : ℝ → ℂ := fun u => (1 - (u : ℂ)) ^ σ * ₂F₁ σ 1 1 (u : ℂ)
  have hn : ∀ u ∈ Ioo (-1 : ℝ) 1, ‖(u : ℂ)‖ < 1 := fun u hu => by
    rw [Complex.norm_real, Real.norm_eq_abs, abs_lt]; exact hu
  have hslit : ∀ u ∈ Ioo (-1 : ℝ) 1, 1 - (u : ℂ) ∈ slitPlane := fun u hu => by
    rw [show 1 - (u : ℂ) = ((1 - u : ℝ) : ℂ) by push_cast; ring]
    exact ofReal_mem_slitPlane.2 (by linarith [hu.2])
  have hd : ∀ u ∈ Ioo (-1 : ℝ) 1, HasDerivAt g 0 u := by
    intro u hu
    have h1 : HasDerivAt (fun z : ℂ => (1 - z) ^ σ) (σ * (1 - (u : ℂ)) ^ (σ - 1) * (-1)) (u : ℂ) :=
      ((hasDerivAt_id (u : ℂ)).const_sub 1).cpow_const (hslit u hu)
    have h2 := (h1.mul (hasDerivAt_F h (hn u hu))).comp_ofReal
    convert h2 using 1
    have hne : 1 - (u : ℂ) ≠ 0 := slitPlane_ne_zero (hslit u hu)
    have e := binom_ode h (hn u hu)
    have hp : (1 - (u : ℂ)) ^ σ = (1 - (u : ℂ)) ^ (σ - 1) * (1 - (u : ℂ)) := by
      conv_lhs => rw [show σ = (σ - 1) + 1 by ring]
      rw [cpow_add _ _ hne, cpow_one]
    rw [hp]
    linear_combination -(1 - (u : ℂ)) ^ (σ - 1) * e
  have hc := isOpen_Ioo.is_const_of_deriv_eq_zero isPreconnected_Ioo
    (fun u hu => (hd u hu).differentiableAt.differentiableWithinAt)
    (fun u hu => (hd u hu).deriv) ht (show (0 : ℝ) ∈ Ioo (-1 : ℝ) 1 by norm_num)
  simp only [g] at hc
  rw [hc]; simp [ordinaryHypergeometric_zero]

/-- (x)ₙ with x + j + 1: false at x = 0, n = 1 (0 vs 1). -/
theorem wrong_poch_eq_prod (x : ℂ) (n : ℕ) : (ascPochhammer ℂ n).eval x = ∏ j ∈ range n, (x + j + 1) := by
  induction n with
  | zero => simp
  | succ n ih => rw [ascPochhammer_succ_eval, ih, prod_range_succ]

/-- (x)ₙ ≠ 0 when x is not a natural: false at x = −1, n = 2 ((−1)·0 = 0). -/
theorem wrong_poch_ne_zero {x : ℂ} (hx : ∀ k : ℕ, (k : ℂ) ≠ x) (n : ℕ) : (ascPochhammer ℂ n).eval x ≠ 0 := by
  rw [Ne, ascPochhammer_eval_eq_zero_iff]
  rintro ⟨k, -, hk⟩; exact hx k hk

/-- Euler's sequence with (k + 1)!: false at x = k = 1 (1/2 vs 1). -/
theorem wrong_GammaSeq_eq (x : ℂ) (k : ℕ) :
    GammaSeq x k = (k : ℂ) ^ x * ((k + 1).factorial : ℂ) / (ascPochhammer ℂ (k + 1)).eval x := by
  rw [GammaSeq, poch_eq_prod]

/-- Tₖ(ρ, 1; 1) > 1: false at k = 0, where it is 1. -/
theorem wrong_E_real {ρ : ℝ} (hρ : 0 < ρ) (k : ℕ) : ∃ x : ℝ, 1 < x ∧ T (ρ : ℂ) 1 1 k = x := by
  induction k with
  | zero => exact ⟨1, one_pos, by simp⟩
  | succ k ih =>
    obtain ⟨x, hx, e⟩ := ih
    refine ⟨(ρ + k) / (k + 1) * x, by positivity, ?_⟩
    have h := E_succ (ND_re (σ := (ρ : ℂ)) (by simpa using hρ)) k
    have hk : (k : ℂ) + 1 ≠ 0 := by exact_mod_cast k.succ_ne_zero
    rw [e] at h
    push_cast
    field_simp
    linear_combination h

/-- The ratio's limit as 1: false wherever the hypotheses hold (the limit is 0), e.g. a = b = 1, c = 1/2. -/
theorem wrong_ratio_tendsto {a b c : ℂ} (h : ND a b c) (hσ : 0 < (a + b - c).re) :
    Tendsto (fun k : ℕ => ‖(T a b c k - Gamma c * Gamma (a + b - c) / (Gamma a * Gamma b) *
      T (a + b - c) 1 1 k) / T ((a + b - c).re : ℂ) 1 1 k‖) atTop (𝓝 1) := by
  set σ := a + b - c with hσdef
  set ρ : ℂ := (σ.re : ℂ) with hρdef
  set L := Gamma c * Gamma σ / (Gamma a * Gamma b) with hL
  have ha : ∀ k : ℕ, (k : ℂ) ≠ -a := fun k => (h k).1
  have hb : ∀ k : ℕ, (k : ℂ) ≠ -b := fun k => (h k).2.1
  have hc : ∀ k : ℕ, (k : ℂ) ≠ -c := fun k => (h k).2.2
  have hs : ∀ k : ℕ, (k : ℂ) ≠ -σ := fun k => (ND_re hσ k).1
  have hr : ∀ k : ℕ, (k : ℂ) ≠ -ρ := fun k => (ND_re (σ := ρ) (by simpa [hρdef] using hσ) k).1
  have h1 : ∀ k : ℕ, (k : ℂ) ≠ -1 := fun k => (ND_re hσ k).2.1
  have pole : ∀ {x : ℂ}, (∀ k : ℕ, (k : ℂ) ≠ -x) → ∀ k : ℕ, x ≠ -k :=
    fun hx k e => hx k (by rw [e]; ring)
  have hGa := Gamma_ne_zero (pole ha)
  have hGb := Gamma_ne_zero (pole hb)
  have hGs := Gamma_ne_zero (pole hs)
  have hlim : Tendsto (fun k : ℕ => GammaSeq ρ k * (GammaSeq c k / (GammaSeq a k * GammaSeq b k) -
      L / GammaSeq σ k)) atTop (𝓝 (Gamma ρ * (Gamma c / (Gamma a * Gamma b) - L / Gamma σ))) :=
    (GammaSeq_tendsto_Gamma ρ).mul (((GammaSeq_tendsto_Gamma c).div ((GammaSeq_tendsto_Gamma a).mul
      (GammaSeq_tendsto_Gamma b)) (mul_ne_zero hGa hGb)).sub ((tendsto_const_nhds).div
      (GammaSeq_tendsto_Gamma σ) hGs))
  have h0 : Gamma ρ * (Gamma c / (Gamma a * Gamma b) - L / Gamma σ) = 0 := by
    rw [hL]; field_simp; ring
  rw [h0] at hlim
  have hlim' := hlim.norm
  rw [norm_zero] at hlim'
  rw [← tendsto_add_atTop_iff_nat 1]
  refine hlim'.congr' (eventually_atTop.2 ⟨1, fun k hk => ?_⟩)
  have hk0 : (k : ℂ) ≠ 0 := by exact_mod_cast (show k ≠ 0 by omega)
  have hkpos : 0 < k := by omega
  have hpow : (k : ℂ) ^ σ = (k : ℂ) ^ a * (k : ℂ) ^ b / (k : ℂ) ^ c := by
    rw [hσdef, cpow_sub _ _ hk0, cpow_add _ _ hk0]
  have hnorm : ‖(k : ℂ) ^ σ‖ = ‖(k : ℂ) ^ ρ‖ := by
    rw [norm_natCast_cpow_of_pos hkpos, norm_natCast_cpow_of_pos hkpos, hρdef, ofReal_re]
  have nk : ∀ x : ℂ, (k : ℂ) ^ x ≠ 0 := fun x e => hk0 ((cpow_eq_zero_iff _ _).1 e).1
  have hf : (k.factorial : ℂ) ≠ 0 := by exact_mod_cast k.factorial_ne_zero
  have hf1 : ((k + 1).factorial : ℂ) ≠ 0 := by exact_mod_cast (k + 1).factorial_ne_zero
  have Pa := poch_ne_zero ha (k + 1)
  have Pb := poch_ne_zero hb (k + 1)
  have Pc := poch_ne_zero hc (k + 1)
  have Ps := poch_ne_zero hs (k + 1)
  have Pr := poch_ne_zero hr (k + 1)
  have P1 := poch_ne_zero h1 (k + 1)
  have key : (T a b c (k + 1) - L * T σ 1 1 (k + 1)) / T ρ 1 1 (k + 1) =
      ((k : ℂ) ^ σ / (k : ℂ) ^ ρ) * (GammaSeq ρ k * (GammaSeq c k / (GammaSeq a k * GammaSeq b k) -
        L / GammaSeq σ k)) := by
    simp only [T, ordinaryHypergeometricCoefficient, GammaSeq_eq]
    rw [hpow]
    have := nk a; have := nk b; have := nk c; have := nk ρ
    field_simp
  show _ = ‖(T a b c (k + 1) - L * T σ 1 1 (k + 1)) / T ρ 1 1 (k + 1)‖
  rw [key, norm_mul ((k : ℂ) ^ σ / (k : ℂ) ^ ρ), norm_div, hnorm, div_self (norm_ne_zero_iff.2 (nk ρ)), one_mul]

/-- The sum as (1 − t)^ρ: false at ρ = 1, t = 1/2 (2 vs 1/2). -/
theorem wrong_hasSum_E_real {ρ : ℝ} (hρ : 0 < ρ) {t : ℝ} (ht : t ∈ Ico (0 : ℝ) 1) :
    HasSum (fun k : ℕ => ‖T (ρ : ℂ) 1 1 k‖ * t ^ k) ((1 - t) ^ ρ) := by
  have hN : ND (ρ : ℂ) 1 1 := ND_re (by simpa using hρ)
  have hn : ‖(t : ℂ)‖ < 1 := by
    rw [Complex.norm_real, Real.norm_eq_abs, abs_lt]; constructor <;> linarith [ht.1, ht.2]
  have h1t : (0 : ℝ) < 1 - t := by linarith [ht.2]
  have hb := binom hN (t := t) ⟨by linarith [ht.1], ht.2⟩
  rw [show (1 - (t : ℂ)) ^ (ρ : ℂ) = (((1 - t) ^ ρ : ℝ) : ℂ) by
    rw [ofReal_cpow h1t.le]; push_cast; ring] at hb
  have hF : ₂F₁ (ρ : ℂ) 1 1 (t : ℂ) = (((1 - t) ^ (-ρ) : ℝ) : ℂ) := by
    rw [Real.rpow_neg h1t.le, ofReal_inv]; exact eq_inv_of_mul_eq_one_right hb
  have hs := hasSum_F hN hn
  rw [hF] at hs
  refine Complex.hasSum_ofReal.1 ?_
  convert hs using 1
  funext k
  obtain ⟨x, hx, e⟩ := E_real hρ k
  rw [e, Complex.norm_real, Real.norm_of_nonneg hx.le]; push_cast; ring

/-- The limit for p ≥ 0: false at p = 0, A = 1 (the limit is 1). -/
theorem wrong_tendsto_one_sub_rpow {p : ℝ} (hp : 0 ≤ p) (A : ℝ) :
    Tendsto (fun t : ℝ => (1 - t) ^ p * A) (𝓝[<] 1) (𝓝 0) := by
  have hc : ContinuousAt (fun t : ℝ => (1 - t) ^ p * A) 1 :=
    ((continuousAt_const.sub continuousAt_id).rpow_const (Or.inr hp.le)).mul continuousAt_const
  have h0 : (fun t : ℝ => (1 - t) ^ p * A) 1 = 0 := by simp [Real.zero_rpow hp.ne']
  rw [← h0]; exact hc.tendsto.mono_left nhdsWithin_le_nhds

/-- The Abelian limit for Re σ ≥ 0: false at a = b = 1, c = 2, where ₂F₁ = −log(1 − t)/t → ∞ while the claimed limit is
Γ(0) = 0 in Mathlib. -/
theorem wrong_abel {a b c : ℂ} (h : ND a b c) (hσ : 0 ≤ (a + b - c).re) :
    Tendsto (fun t : ℝ => (1 - (t : ℂ)) ^ (a + b - c) * ₂F₁ a b c (t : ℂ)) (𝓝[<] 1)
      (𝓝 (Gamma c * Gamma (a + b - c) / (Gamma a * Gamma b))) := by
  have hrat := ratio_tendsto h hσ
  set σ := a + b - c with hσdef
  set ρr := σ.re with hρr
  set L := Gamma c * Gamma σ / (Gamma a * Gamma b) with hL
  have hNs : ND σ 1 1 := ND_re hσ
  have hNr : ND (ρr : ℂ) 1 1 := ND_re (by simpa using hσ)
  rw [Metric.tendsto_nhds]
  intro ε hε
  obtain ⟨N, hN⟩ := eventually_atTop.1 (hrat.eventually (eventually_lt_nhds (half_pos hε)))
  set D : ℕ → ℂ := fun k => T a b c k - L * T σ 1 1 k with hD
  set A := ∑ k ∈ range N, ‖D k‖ with hA
  filter_upwards [(tendsto_one_sub_rpow hσ A).eventually (eventually_lt_nhds (half_pos hε)),
    Ioo_mem_nhdsLT (show (0 : ℝ) < 1 by norm_num)] with t ht ht01
  have hn : ‖(t : ℂ)‖ < 1 := by
    rw [Complex.norm_real, Real.norm_eq_abs, abs_lt]; constructor <;> linarith [ht01.1, ht01.2]
  have h1t : (0 : ℝ) < 1 - t := by linarith [ht01.2]
  have hsD : HasSum (fun k : ℕ => D k * (t : ℂ) ^ k) (₂F₁ a b c (t : ℂ) - L * ₂F₁ σ 1 1 (t : ℂ)) := by
    convert (hasSum_F h hn).sub ((hasSum_F hNs hn).mul_left L) using 1; funext k; simp only [hD]; ring
  have hb := binom hNs (t := t) ⟨by linarith [ht01.1], ht01.2⟩
  have heq : (1 - (t : ℂ)) ^ σ * ₂F₁ a b c (t : ℂ) - L =
      (1 - (t : ℂ)) ^ σ * (₂F₁ a b c (t : ℂ) - L * ₂F₁ σ 1 1 (t : ℂ)) := by
    linear_combination L * hb
  have hnorm : ‖(1 - (t : ℂ)) ^ σ‖ = (1 - t) ^ ρr := by
    rw [show 1 - (t : ℂ) = ((1 - t : ℝ) : ℂ) by push_cast; ring, norm_cpow_eq_rpow_re_of_pos h1t]
  have hg := ((hasSum_E_real hσ ⟨ht01.1.le, ht01.2⟩).mul_left (ε / 2)).add
    (hasSum_sum_of_ne_finset_zero (s := range N) (f := fun k : ℕ => if k ∈ range N then ‖D k‖ * t ^ k else 0)
      (fun k hk => ite_eq_right hk))
  have hle := hsD.norm_le_of_bounded hg (fun k => by
    have htk : 0 ≤ t ^ k := pow_nonneg ht01.1.le k
    rw [norm_mul, norm_pow, Complex.norm_real, Real.norm_of_nonneg ht01.1.le]
    by_cases hk : k ∈ range N
    · rw [ite_eq_left hk]
      have : 0 ≤ ε / 2 * (‖T (ρr : ℂ) 1 1 k‖ * t ^ k) := by positivity
      linarith
    · rw [ite_eq_right hk, add_zero]
      have hkN : N ≤ k := by simpa using hk
      have hr := hN k hkN
      have hT : T (ρr : ℂ) 1 1 k ≠ 0 := by
        obtain ⟨x, hx, e⟩ := E_real hσ k; rw [e]; exact_mod_cast hx.ne'
      rw [norm_div, div_lt_iff₀ (norm_pos_iff.2 hT)] at hr
      nlinarith)
  have hfin : ∑ k ∈ range N, (if k ∈ range N then ‖D k‖ * t ^ k else 0) ≤ A := by
    rw [hA]; refine sum_le_sum fun k hk => ?_
    rw [ite_eq_left hk]
    exact mul_le_of_le_one_right (norm_nonneg _) (pow_le_one₀ ht01.1.le ht01.2.le)
  have hpow : (1 - t) ^ ρr * (1 - t) ^ (-ρr) = 1 := by
    rw [Real.rpow_neg h1t.le, mul_inv_cancel₀ (Real.rpow_pos_of_pos h1t _).ne']
  have hp0 : 0 ≤ (1 - t) ^ ρr := (Real.rpow_pos_of_pos h1t _).le
  rw [dist_eq_norm, heq, norm_mul, hnorm]
  calc (1 - t) ^ ρr * ‖₂F₁ a b c (t : ℂ) - L * ₂F₁ σ 1 1 (t : ℂ)‖
      ≤ (1 - t) ^ ρr * (ε / 2 * (1 - t) ^ (-ρr) + A) :=
        mul_le_mul_of_nonneg_left (hle.trans (by linarith)) hp0
    _ = ε / 2 + (1 - t) ^ ρr * A := by rw [mul_add, ← mul_assoc, mul_comm _ (ε / 2), mul_assoc, hpow, mul_one]
    _ < ε := by linarith

/-- ND with c − m: false at a = b = c = 1, m = 1. -/
theorem wrong_ND.add_nat {a b c : ℂ} (h : ND a b c) (m : ℕ) : ND (a + m) (b + m) (c - m) := by
  induction m with
  | zero => simpa using h
  | succ m ih => convert ih.succ using 1 <;> push_cast <;> ring

/-- Pₘ's step with c + m + 1: false at a = b = c = 1, m = 0 (1 vs 1/2). -/
theorem wrong_Pm_succ (a b c : ℂ) (m : ℕ) : Pm a b c (m + 1) = Pm a b c m * ((a + m) * (b + m) / (c + m + 1)) :=
  prod_range_succ _ _

/-- Pₘ with (c + 1)ₘ: false at a = b = c = 1, m = 1 (1 vs 1/2). -/
theorem wrong_Pm_eq (a b c : ℂ) (m : ℕ) :
    Pm a b c m = (ascPochhammer ℂ m).eval a * (ascPochhammer ℂ m).eval b / (ascPochhammer ℂ m).eval (c + 1) := by
  simp only [Pm, poch_eq_prod, prod_div_distrib, prod_mul_distrib]

/-- The m-th derivative with c for c + m: false at a = b = c = 1, m = 1, t = 1/2 (4 vs 12). -/
theorem wrong_iteratedDeriv_F {a b c : ℂ} (h : ND a b c) (m : ℕ) {t : ℝ} (ht : t ∈ Ioo (-1 : ℝ) 1) :
    iteratedDeriv m (fun u : ℝ => ₂F₁ a b c (u : ℂ)) t =
      Pm a b c m * ₂F₁ (a + m) (b + m) c (t : ℂ) := by
  induction m generalizing t with
  | zero => simp [Pm]
  | succ m ih =>
    have hn : ‖(t : ℂ)‖ < 1 := by
      rw [Complex.norm_real, Real.norm_eq_abs, abs_lt]; exact ht
    have hev : iteratedDeriv m (fun u : ℝ => ₂F₁ a b c (u : ℂ)) =ᶠ[𝓝 t]
        fun u : ℝ => Pm a b c m * ₂F₁ (a + m) (b + m) (c + m) (u : ℂ) :=
      eventually_of_mem (isOpen_Ioo.mem_nhds ht) fun u hu => ih hu
    rw [iteratedDeriv_succ, hev.deriv_eq]
    have hd := ((hasDerivAt_F (h.add_nat m) hn).comp_ofReal).const_mul (Pm a b c m)
    rw [hd.deriv, Pm_succ]
    have e : ∀ x : ℂ, x + ((m + 1 : ℕ) : ℂ) = x + m + 1 := fun x => by push_cast; ring
    rw [e a, e b, e c]; ring

/-- The limit with (σ + 1)ₘ: false at a = b = 1, c = 1/2, m = 1, where C = π/2 ≠ 0 (3/2 vs 5/2). -/
theorem wrong_deriv_limit {a b c : ℂ} (h : ND a b c) (hσ : ∀ k : ℕ, a + b - c ≠ -k) (m : ℕ)
    (hm : 0 < (a + b - c).re + m) :
    Tendsto (fun t : ℝ => (1 - (t : ℂ)) ^ (a + b - c + m) * iteratedDeriv m (fun u : ℝ => ₂F₁ a b c (u : ℂ)) t)
      (𝓝[<] 1) (𝓝 (Gamma c * Gamma (a + b - c) / (Gamma a * Gamma b) * (ascPochhammer ℂ m).eval (a + b - c + 1))) := by
  have e : (a + m) + (b + m) - (c + m) = a + b - c + m := by ring
  have hm' : 0 < ((a + m) + (b + m) - (c + m)).re := by rw [e]; simpa using hm
  have hab := (abel (h.add_nat m) hm').const_mul (Pm a b c m)
  rw [e] at hab
  have pole : ∀ {x : ℂ}, (∀ k : ℕ, (k : ℂ) ≠ -x) → ∀ k : ℕ, x ≠ -k :=
    fun hx k e => hx k (by rw [e]; ring)
  have ha := pole fun k => (h k).1
  have hb := pole fun k => (h k).2.1
  have hc := pole fun k => (h k).2.2
  have q : ∀ x : ℂ, (∀ k : ℕ, x ≠ -k) → Gamma (x + m) = Gamma x * (ascPochhammer ℂ m).eval x := fun x hx => by
    rw [← Gamma_add_nat_div_Gamma_eq x hx]; field_simp [Gamma_ne_zero hx]
  have hval : Pm a b c m * (Gamma (c + m) * Gamma (a + b - c + m) / (Gamma (a + m) * Gamma (b + m))) =
      Gamma c * Gamma (a + b - c) / (Gamma a * Gamma b) * (ascPochhammer ℂ m).eval (a + b - c) := by
    rw [Pm_eq, q a ha, q b hb, q c hc, q _ hσ]
    have := Gamma_ne_zero ha; have := Gamma_ne_zero hb
    have := poch_ne_zero (fun k => (h k).1) m; have := poch_ne_zero (fun k => (h k).2.1) m
    have := poch_ne_zero (fun k => (h k).2.2) m
    field_simp
  rw [hval] at hab
  refine hab.congr' ?_
  filter_upwards [Ioo_mem_nhdsLT (show (-1 : ℝ) < 1 by norm_num)] with t ht
  rw [iteratedDeriv_F h m ht]; ring

/-- Analytic at t = 1: false at a = b = c = 1, where ₂F₁ = 1/(1 − t) is unbounded. -/
theorem wrong_analyticAt_F {a b c : ℂ} (h : ND a b c) {t : ℝ} (ht : t ∈ Ioc (-1 : ℝ) 1) :
    AnalyticAt ℝ (fun u : ℝ => ₂F₁ a b c (u : ℂ)) t := by
  have hr := ordinaryHypergeometricSeries_radius_eq_one ℂ a b c h
  have hb := (ordinaryHypergeometricSeries ℂ a b c).hasFPowerSeriesOnBall (by rw [hr]; exact one_pos)
  have hc : AnalyticAt ℂ (₂F₁ a b c) (t : ℂ) := by
    refine hb.analyticAt_of_mem ?_
    rw [hr, Metric.mem_eball, edist_dist, ENNReal.ofReal_lt_one, dist_zero_right, Complex.norm_real,
      Real.norm_eq_abs, abs_lt]
    exact ht
  exact hc.restrictScalars.comp (ofRealCLM.analyticAt t)

/-- From the right of 1: false at a = b = c = 1, g = 0, `not_analytic_control`. -/
theorem wrong_not_analytic {a b c : ℂ} (h : ND a b c) (hσ : ∀ k : ℕ, a + b - c ≠ -k) :
    ¬ ∃ g : ℝ → ℂ, AnalyticAt ℝ g 1 ∧ g =ᶠ[𝓝[>] 1] fun u : ℝ => ₂F₁ a b c (u : ℂ) := by
  rintro ⟨g, hg, hgF⟩
  obtain ⟨m, hm⟩ : ∃ m : ℕ, 0 < (a + b - c).re + m := by
    obtain ⟨m, hm⟩ := exists_nat_gt (-(a + b - c).re); exact ⟨m, by linarith⟩
  have hlim := deriv_limit h hσ m hm
  have hcont : ContinuousAt (iteratedDeriv m g) 1 := by
    rw [iteratedDeriv_eq_iterate]; exact (hg.iterated_deriv m).continuousAt
  set B := ‖iteratedDeriv m g 1‖ + 1
  have hB : ∀ᶠ t in 𝓝 (1 : ℝ), ‖iteratedDeriv m g t‖ < B :=
    hcont.norm.eventually (eventually_lt_nhds (lt_add_one _))
  obtain ⟨u, hu, h1u, hsub⟩ := mem_nhdsWithin.1 hgF
  have hV : IsOpen (u ∩ Iio 1) := hu.inter isOpen_Iio
  have hzero : Tendsto (fun t : ℝ => (1 - (t : ℂ)) ^ (a + b - c + m) *
      iteratedDeriv m (fun u : ℝ => ₂F₁ a b c (u : ℂ)) t) (𝓝[<] 1) (𝓝 0) := by
    refine squeeze_zero_norm' ?_ (tendsto_one_sub_rpow hm B)
    filter_upwards [nhdsWithin_le_nhds hB, inter_mem_nhdsWithin (Iio 1) (hu.mem_nhds h1u)] with t htB htV
    have htV' : t ∈ u ∩ Iio 1 := ⟨htV.2, htV.1⟩
    have hev : g =ᶠ[𝓝 t] fun u : ℝ => ₂F₁ a b c (u : ℂ) :=
      eventually_of_mem (hV.mem_nhds htV') fun x hx => hsub hx
    have h1t : (0 : ℝ) < 1 - t := by linarith [show t < 1 from htV.1]
    rw [norm_mul, ← (hev.iteratedDeriv m).eq_of_nhds, show 1 - (t : ℂ) = ((1 - t : ℝ) : ℂ) by push_cast; ring,
      norm_cpow_eq_rpow_re_of_pos h1t]
    simp only [add_re, natCast_re]
    exact mul_le_mul_of_nonneg_left htB.le (Real.rpow_nonneg h1t.le _)
  have h0 := tendsto_nhds_unique hlim hzero
  have pole : ∀ {x : ℂ}, (∀ k : ℕ, (k : ℂ) ≠ -x) → ∀ k : ℕ, x ≠ -k :=
    fun hx k e => hx k (by rw [e]; ring)
  have hP := poch_ne_zero (x := a + b - c) (fun k e => hσ k (by linear_combination e)) m
  exact mul_ne_zero (div_ne_zero (mul_ne_zero (Gamma_ne_zero (pole fun k => (h k).2.2)) (Gamma_ne_zero hσ))
    (mul_ne_zero (Gamma_ne_zero (pole fun k => (h k).1)) (Gamma_ne_zero (pole fun k => (h k).2.1)))) hP h0

/-- With φ(x⁰) = φ(1), x ↦ x φ(1) is analytic: false for φ = ₂F₁(2, 1; 1), whose hypothesis is `not_analytic`. -/
theorem wrong_not_analytic_sq {φ : ℂ → ℂ}
    (hφ : ¬ ∃ g : ℝ → ℂ, AnalyticAt ℝ g 1 ∧ g =ᶠ[𝓝[<] 1] fun u : ℝ => φ (u : ℂ)) :
    ¬ ∃ g : ℝ → ℂ, AnalyticAt ℝ g 1 ∧ g =ᶠ[𝓝[<] 1] fun x : ℝ => (x : ℂ) * φ ((x : ℂ) ^ 0) := by
  rintro ⟨g, hg, hgy⟩
  set r : ℝ → ℝ := fun t => Real.exp (Real.log t / 2) with hrdef
  have r1 : r 1 = 1 := by simp [hrdef]
  have hr : AnalyticAt ℝ r 1 := ((analyticAt_log one_pos).div_const (c := (2 : ℝ))).rexp'
  have hg' : AnalyticAt ℝ g (r 1) := by rw [r1]; exact hg
  refine hφ ⟨fun t => (r t)⁻¹ • g (r t), (hr.inv (by rw [r1]; exact one_ne_zero)).smul (hg'.comp hr), ?_⟩
  have hT : Tendsto r (𝓝[<] 1) (𝓝[<] 1) := by
    refine tendsto_nhdsWithin_iff.2 ⟨?_, ?_⟩
    · have := hr.continuousAt.tendsto; rw [r1] at this; exact this.mono_left nhdsWithin_le_nhds
    · filter_upwards [Ioo_mem_nhdsLT (show (0 : ℝ) < 1 by norm_num)] with t ht
      show Real.exp (Real.log t / 2) < 1
      rw [Real.exp_lt_one_iff]; linarith [Real.log_neg ht.1 ht.2]
  filter_upwards [hgy.comp_tendsto hT, Ioo_mem_nhdsLT (show (0 : ℝ) < 1 by norm_num)] with t ht ht01
  simp only [Function.comp_apply] at ht
  have hrt : r t ^ 2 = t := by
    simp only [hrdef]
    rw [sq, ← Real.exp_add, show Real.log t / 2 + Real.log t / 2 = Real.log t by ring, Real.exp_log ht01.1]
  have hr0 : ((r t : ℝ) : ℂ) ≠ 0 := ofReal_ne_zero.2 (Real.exp_pos _).ne'
  show (r t)⁻¹ • g (r t) = φ (t : ℂ)
  rw [ht, ← ofReal_pow, hrt, Complex.real_smul, ofReal_inv, ← mul_assoc, inv_mul_cancel₀ hr0, one_mul]

/-- σ = s + 1 − n: false at n = 2, s = 0. -/
theorem wrong_sigma_abk (n : ℕ) (s : ℂ) : (1 + s) / 2 + (2 + s) / 2 - ((n : ℂ) + 1) / 2 = s + 1 - n := by ring

/-- σ off the poles when Re s ≠ 0: false at n = 0, s = −1 (σ = 0). -/
theorem wrong_not_pole_abk (n : ℕ) {s : ℂ} (hs : s.re ≠ 0) :
    ∀ k : ℕ, (1 + s) / 2 + (2 + s) / 2 - ((n : ℂ) + 1) / 2 ≠ -k := by
  rw [sigma_abk]; exact not_pole_of_im (by simpa using hs)

/-- The light-cone limit with (σ − 1)ₘ: false at n = 0, s = I, m = 1 (1 + I vs I; C(0, I) ≠ 0 by `Cns_ne_zero`). -/
theorem wrong_lightcone_coeff (n : ℕ) {s : ℂ} (hs : s.im ≠ 0) (m : ℕ) (hm : (n : ℝ) / 2 - 1 - s.re < m) :
    Tendsto (fun t : ℝ => (1 - (t : ℂ)) ^ (s + 1 - n / 2 + m) *
      iteratedDeriv m (fun u : ℝ => ₂F₁ ((1 + s) / 2) ((2 + s) / 2) (((n : ℂ) + 1) / 2) (u : ℂ)) t)
      (𝓝[<] 1) (𝓝 (Cns n s * (ascPochhammer ℂ m).eval (s - n / 2))) := by
  have hre : 0 < ((1 + s) / 2 + (2 + s) / 2 - ((n : ℂ) + 1) / 2).re + m := by
    rw [sigma_abk]; simp; linarith
  have := deriv_limit (ND_abk n hs) (not_pole_abk n hs) m hre
  rw [sigma_abk] at this
  exact this

/-- y not analytic when Re s ≠ 0: false at s = −1, where α = 0, ₂F₁ = 1 and y = x. -/
theorem wrong_y_not_analytic (n : ℕ) {s : ℂ} (hs : s.re ≠ 0) :
    ¬ ∃ g : ℝ → ℂ, AnalyticAt ℝ g 1 ∧ g =ᶠ[𝓝[<] 1]
      fun x : ℝ => (x : ℂ) * ₂F₁ ((1 + s) / 2) ((2 + s) / 2) (((n : ℂ) + 1) / 2) ((x : ℂ) ^ 2) :=
  not_analytic_sq (not_analytic (ND_abk n hs) (not_pole_abk n hs))

/-- The limit for Re p ≥ 0: false at p = 0, φ = 1 (the limit is 1). -/
theorem wrong_tendsto_cpow_mul {p : ℂ} (hp : 0 ≤ p.re) {φ : ℝ → ℂ} (hφ : ContinuousAt φ 1) :
    Tendsto (fun t : ℝ => (1 - (t : ℂ)) ^ p * φ t) (𝓝[<] 1) (𝓝 0) := by
  have hB : ∀ᶠ t in 𝓝 (1 : ℝ), ‖φ t‖ < ‖φ 1‖ + 1 :=
    hφ.norm.eventually (eventually_lt_nhds (lt_add_one _))
  refine squeeze_zero_norm' ?_ (tendsto_one_sub_rpow hp (‖φ 1‖ + 1))
  filter_upwards [nhdsWithin_le_nhds hB, self_mem_nhdsWithin] with t htB (ht : t < 1)
  have h1t : (0 : ℝ) < 1 - t := by linarith
  rw [norm_mul, show 1 - (t : ℂ) = ((1 - t : ℝ) : ℂ) by push_cast; ring, norm_cpow_eq_rpow_re_of_pos h1t]
  exact mul_le_mul_of_nonneg_left htB.le (Real.rpow_nonneg h1t.le _)

/-- Hₘ analytic for continuous h: false at h(u) = |u|, S = ℝ, m = 0. -/
theorem wrong_Hs_analytic {σ : ℂ} {h : ℝ → ℂ} {S : Set ℝ} (hh : ContinuousOn h S) (m : ℕ) :
    AnalyticOnNhd ℝ (Hs σ h m) S := by
  induction m with
  | zero => exact hh
  | succ m ih =>
    intro u hu
    simp only [Hs]
    exact (analyticAt_const.mul (ih u hu)).add
      ((analyticAt_const.sub (ofRealCLM.analyticAt u)).mul (ih.deriv u hu))

/-- Hₘ(1) with h(0): false at m = 0, h(u) = u (1 vs 0). -/
theorem wrong_Hs_one (σ : ℂ) (h : ℝ → ℂ) (m : ℕ) : Hs σ h m 1 = (ascPochhammer ℂ m).eval σ * h 0 := by
  induction m with
  | zero => simp [Hs]
  | succ m ih =>
    simp only [Hs, ofReal_one, sub_self, zero_mul, add_zero]
    rw [ih, ascPochhammer_succ_eval]; ring

/-- The form's m-th derivative with exponent −σ + m: false at σ = C' = 1, h₁ = 0, h₂ = 1, S = ℝ, m = 1, t = 1/2 (4 vs
1). -/
theorem wrong_iteratedDeriv_form {σ C' : ℂ} {h₁ h₂ : ℝ → ℂ} {S : Set ℝ} (hS : IsOpen S)
    (h1 : AnalyticOnNhd ℝ h₁ S) (h2 : AnalyticOnNhd ℝ h₂ S) (m : ℕ) {t : ℝ} (ht : t ∈ S ∩ Iio 1) :
    iteratedDeriv m (fun u : ℝ => h₁ u + C' * ((1 - (u : ℂ)) ^ (-σ) * h₂ u)) t =
      deriv^[m] h₁ t + C' * ((1 - (t : ℂ)) ^ (-σ + m) * Hs σ h₂ m t) := by
  induction m generalizing t with
  | zero => simp [Hs]
  | succ m ih =>
    have hV : IsOpen (S ∩ Iio 1) := hS.inter isOpen_Iio
    have ev : iteratedDeriv m (fun u : ℝ => h₁ u + C' * ((1 - (u : ℂ)) ^ (-σ) * h₂ u)) =ᶠ[𝓝 t]
        fun u => deriv^[m] h₁ u + C' * ((1 - (u : ℂ)) ^ (-σ - m) * Hs σ h₂ m u) :=
      eventually_of_mem (hV.mem_nhds ht) fun u hu => ih hu
    rw [iteratedDeriv_succ, ev.deriv_eq]
    have hslit : 1 - (t : ℂ) ∈ slitPlane := by
      rw [show 1 - (t : ℂ) = ((1 - t : ℝ) : ℂ) by push_cast; ring]
      exact ofReal_mem_slitPlane.2 (by linarith [show t < 1 from ht.2])
    have hne : 1 - (t : ℂ) ≠ 0 := slitPlane_ne_zero hslit
    have d1 : HasDerivAt (deriv^[m] h₁) (deriv^[m + 1] h₁ t) t := by
      rw [Function.iterate_succ_apply']
      exact ((h1.iterated_deriv m) t ht.1).differentiableAt.hasDerivAt
    have dc : HasDerivAt (fun z : ℂ => (1 - z) ^ (-σ - m))
        ((-σ - m) * (1 - (t : ℂ)) ^ (-σ - m - 1) * (-1)) (t : ℂ) :=
      ((hasDerivAt_id (t : ℂ)).const_sub 1).cpow_const hslit
    have dH : HasDerivAt (Hs σ h₂ m) (deriv (Hs σ h₂ m) t) t :=
      ((Hs_analytic h2 m) t ht.1).differentiableAt.hasDerivAt
    refine (d1.add ((dc.comp_ofReal.mul dH).const_mul C')).deriv.trans ?_
    have e1 : -σ - (m : ℂ) - 1 = -σ - ((m + 1 : ℕ) : ℂ) := by push_cast; ring
    have e2 : (1 - (t : ℂ)) ^ (-σ - (m : ℂ)) = (1 - (t : ℂ)) ^ (-σ - ((m + 1 : ℕ) : ℂ)) * (1 - (t : ℂ)) := by
      rw [show -σ - (m : ℂ) = (-σ - ((m + 1 : ℕ) : ℂ)) + 1 by push_cast; ring, cpow_add _ _ hne, cpow_one]
    rw [e1, e2]
    simp only [Hs]
    push_cast
    ring

/-- The form's limit for Re σ + m ≥ 0: false at σ = 0, m = 0, C' = h₁ = h₂ = 1, f = 2 (2 vs 1). -/
theorem wrong_form_limit {σ C' : ℂ} {h₁ h₂ f : ℝ → ℂ} (h1 : AnalyticAt ℝ h₁ 1) (h2 : AnalyticAt ℝ h₂ 1)
    (hf : f =ᶠ[𝓝[<] 1] fun u => h₁ u + C' * ((1 - (u : ℂ)) ^ (-σ) * h₂ u)) (m : ℕ) (hm : 0 ≤ σ.re + m) :
    Tendsto (fun t : ℝ => (1 - (t : ℂ)) ^ (σ + m) * iteratedDeriv m f t) (𝓝[<] 1)
      (𝓝 (C' * ((ascPochhammer ℂ m).eval σ * h₂ 1))) := by
  obtain ⟨S, hSa, hS, h1S⟩ := eventually_nhds_iff.1 (h1.eventually_analyticAt.and h2.eventually_analyticAt)
  obtain ⟨u, hu, h1u, hsub⟩ := mem_nhdsWithin.1 hf
  have hV : IsOpen (S ∩ u) := hS.inter hu
  have hA1 : AnalyticOnNhd ℝ h₁ (S ∩ u) := fun y hy => (hSa y hy.1).1
  have hA2 : AnalyticOnNhd ℝ h₂ (S ∩ u) := fun y hy => (hSa y hy.1).2
  have hc0 := tendsto_cpow_mul (p := σ + m) (by simpa using hm) ((h1.iterated_deriv m).continuousAt)
  have hc1 : Tendsto (fun t : ℝ => C' * Hs σ h₂ m t) (𝓝[<] 1) (𝓝 (C' * Hs σ h₂ m 1)) :=
    ((continuousAt_const.mul ((Hs_analytic hA2 m) 1 ⟨h1S, h1u⟩).continuousAt).tendsto).mono_left
      nhdsWithin_le_nhds
  rw [← Hs_one, ← zero_add (C' * Hs σ h₂ m 1)]
  refine (hc0.add hc1).congr' ?_
  filter_upwards [inter_mem_nhdsWithin (Iio 1) (hV.mem_nhds ⟨h1S, h1u⟩)] with t ht
  have htV : t ∈ (S ∩ u) ∩ Iio 1 := ⟨ht.2, ht.1⟩
  have hev : f =ᶠ[𝓝 t] fun u => h₁ u + C' * ((1 - (u : ℂ)) ^ (-σ) * h₂ u) :=
    eventually_of_mem ((hV.inter isOpen_Iio).mem_nhds htV) fun x hx => hsub ⟨hx.1.2, hx.2⟩
  rw [(hev.iteratedDeriv m).eq_of_nhds, iteratedDeriv_form hV hA1 hA2 m htV]
  have hne : 1 - (t : ℂ) ≠ 0 := by
    rw [show 1 - (t : ℂ) = ((1 - t : ℝ) : ℂ) by push_cast; ring]
    exact ofReal_ne_zero.2 (by linarith [show t < 1 from ht.1])
  have e1 : (1 - (t : ℂ)) ^ (σ + m) * (1 - (t : ℂ)) ^ (-σ - m) = 1 := by
    rw [← cpow_add _ _ hne, show σ + (m : ℂ) + (-σ - m) = 0 by ring, cpow_zero]
  linear_combination (-(C' * Hs σ h₂ m t)) * e1

/-- Uniqueness with h₂(1) = 2: false at a = b = c = 1, C' = 1/2, h₁ = 0, h₂ = 2 (C = 1), as in `coeff_unique_control`.
-/
theorem wrong_coeff_unique {a b c : ℂ} (h : ND a b c) (hσ : ∀ k : ℕ, a + b - c ≠ -k) {C' : ℂ} {h₁ h₂ : ℝ → ℂ}
    (h1 : AnalyticAt ℝ h₁ 1) (h2 : AnalyticAt ℝ h₂ 1) (h21 : h₂ 1 = 2)
    (hF : (fun u : ℝ => ₂F₁ a b c (u : ℂ)) =ᶠ[𝓝[<] 1]
      fun u => h₁ u + C' * ((1 - (u : ℂ)) ^ (-(a + b - c)) * h₂ u)) :
    C' = Gamma c * Gamma (a + b - c) / (Gamma a * Gamma b) := by
  obtain ⟨m, hm⟩ : ∃ m : ℕ, 0 < (a + b - c).re + m := by
    obtain ⟨m, hm⟩ := exists_nat_gt (-(a + b - c).re); exact ⟨m, by linarith⟩
  have := tendsto_nhds_unique (form_limit h1 h2 hF m hm) (deriv_limit h hσ m hm)
  rw [h21, mul_one] at this
  exact mul_right_cancel₀ (poch_ne_zero (x := a + b - c) (fun k e => hσ k (by linear_combination e)) m) this

/-- Uniqueness with h₂(1) = 2: false wherever ₂F₁(α, β; κ; t) has the form, which the connection formula (DLMF 15.8.4,
not proved here) gives: halve C' and double h₂, so C' = C(n, s)/2 ≠ C(n, s). -/
theorem wrong_lightcone_coeff_unique (n : ℕ) {s : ℂ} (hs : s.im ≠ 0) {C' : ℂ} {h₁ h₂ : ℝ → ℂ}
    (h1 : AnalyticAt ℝ h₁ 1) (h2 : AnalyticAt ℝ h₂ 1) (h21 : h₂ 1 = 2)
    (hF : (fun u : ℝ => ₂F₁ ((1 + s) / 2) ((2 + s) / 2) (((n : ℂ) + 1) / 2) (u : ℂ)) =ᶠ[𝓝[<] 1]
      fun u => h₁ u + C' * ((1 - (u : ℂ)) ^ ((n : ℂ) / 2 - 1 - s) * h₂ u)) :
    C' = Cns n s := by
  have e : -((1 + s) / 2 + (2 + s) / 2 - ((n : ℂ) + 1) / 2) = (n : ℂ) / 2 - 1 - s := by ring
  have := coeff_unique (ND_abk n hs) (not_pole_abk n hs) h1 h2 h21 (by rw [e]; exact hF)
  rw [sigma_abk] at this
  exact this

end

end DSS.Proposition2
