import DSS

/-!
#1135: 25 mutated statements under the proof scripts of the true ones in `DSS/Route3HeadB7.lean` (the per-term bounds
past the head; FORMAL.md row 21). This file must NOT compile. From `lean/`:

    lake env lean review/MustFail1135zy.lean      -- exit 1, with 31 errors (a script can fail at several steps)

It shows that those proof scripts do not close a false goal. Each mutated statement is false at the point its docstring
names. Made by the scratch script `mkreview1135zv.py`, which copies each true theorem and changes only its statement.
-/

namespace DSS.Route3HeadB7

open Complex Finset DSS.Route3 DSS.Route3Interior DSS.Route3Split

open DSS.Route3Cancel (Inputs)

open DSS.DarbouxSigmaB (gam)

noncomputable section

/-- F2/3 in place of F2/2: false at M = M3 3 1, w = 0, ν = 3, j = 0, where only r = 2 has λ = ν, with F2 = 1/2, d = 1
and α⁻¹ + β⁻¹ = 3, so the sides differ by 1/4. -/
theorem wrong_dR_eq {ι : Type*} [Fintype ι] (M : Inputs ι) (w nu : ℝ) (j : ℕ) :
    dR M w nu j = -(cj w nu j * Ss M w nu j + Sd M w nu j) / T w nu (j + 1)
      + ∑ r, (E M w nu r * Xf (M.d r) w (M.lam r) (j + 1) / T w nu (j + 1)
        - E M w nu r * Xf (M.d r) w (M.lam r) j / T w nu j
        + (if M.lam r = nu then M.F2 nu r / 3 * M.d r * (((j : ℂ) + alpha w nu)⁻¹ + ((j : ℂ) + beta w nu)⁻¹)
          else 0)) := by
  rw [← d3_step, dR, R, R, dpsi, sum_add_distrib, sum_sub_distrib]
  ring

/-- n − i in place of n + 1 − i: false at n = 1, f k m = m, 0 against 1. -/
theorem wrong_sum_Icc_shift (n : ℕ) (f : ℕ → ℕ → ℝ) :
    ∑ i ∈ Icc 1 (n + 1), f (i - 1) (n - i) = ∑ k ∈ range (n + 1), f k (n - k) := by
  refine sum_bij' (fun i _ => i - 1) (fun k _ => k + 1) ?_ ?_ ?_ ?_ ?_
  · intro i hi; simp only [mem_Icc] at hi; simp only [mem_range]; omega
  · intro k hk; simp only [mem_range] at hk; simp only [mem_Icc]; omega
  · intro i hi; simp only [mem_Icc] at hi; omega
  · intro k _; omega
  · intro i hi; simp only [mem_Icc] at hi; congr 1; omega

/-- 2j − 2 in place of 2j − 1: false at j = 1, w = 0, u = v = z = t 0, k = 1, lr = Λ = 0, 1/8 against 0. -/
theorem wrong_ss_le (w : ℝ) (hw0 : 0 ≤ w) (hw : w ^ 2 ≤ 20) {u v z : ℕ → ℂ} {ku kv kz Λ lr : ℝ} {j : ℕ}
    (hj : 1 ≤ j) (hu : ∀ l < j, ‖u l‖ ≤ ku * t w l) (hv : ∀ l < j, ‖v l‖ ≤ kv * t w l)
    (hz : ∀ l < j, ‖z l‖ ≤ kz * t w l) (hku : 0 ≤ ku) (hkv : 0 ≤ kv) (hkz : 0 ≤ kz) (hlr : |lr| ≤ Λ) :
    ‖∑ i ∈ Icc 1 j, lapG u v i * ((2 * ((j - i : ℕ) : ℂ) + 1 + lr * w * I) * z (j - i))‖
      ≤ ku * kv * kz * ((2 + t w 1) ^ 2 / 8) * (2 * j - 2 + Λ * w) * t w (j - 1) := by
  have hΛ : 0 ≤ Λ := (abs_nonneg _).trans hlr
  have hJ : (1 : ℝ) ≤ j := by exact_mod_cast hj
  have hB : 0 ≤ 2 * (j : ℝ) - 1 + Λ * w := by nlinarith
  set C := ku * kv * kz * ((2 + t w 1) / 8) * (2 * j - 1 + Λ * w) with hC
  have hC0 : 0 ≤ C := by have := t_pos w 1; positivity
  have hterm : ∀ i ∈ Icc 1 j, ‖lapG u v i * ((2 * ((j - i : ℕ) : ℂ) + 1 + lr * w * I) * z (j - i))‖
      ≤ C * (t w (i - 1) * t w (j - i)) := by
    intro i hi
    obtain ⟨hi1, hij⟩ := mem_Icc.1 hi
    have hg := norm_lapG_le w hw hi1 (fun l hl => hu l (by omega)) (fun l hl => hv l (by omega)) hku hkv
    have hs := B4_s w lr (Λ - 2) (j - i) hw0 (by linarith)
    rw [sub_add_cancel] at hs
    have hzz := hz (j - i) (by omega)
    have hi' : (1 : ℝ) ≤ i := by exact_mod_cast hi1
    have hji : ((j - i : ℕ) : ℝ) ≤ j - 1 := by rw [Nat.cast_sub hij]; linarith
    have ht1 := t_pos w (i - 1)
    have ht2 := t_pos w (j - i)
    have ht0 := t_pos w 1
    rw [norm_mul, norm_mul]
    calc ‖lapG u v i‖ * (‖(2 * ((j - i : ℕ) : ℂ) + 1 + lr * w * I)‖ * ‖z (j - i)‖)
        ≤ (ku * kv * (gam (t w 1) * t w (i - 1) / i) / 3)
          * ((2 * ((j - i : ℕ) : ℝ) + 1 + Λ * w) * (kz * t w (j - i))) := by
          refine mul_le_mul hg (mul_le_mul hs hzz (norm_nonneg _) (by positivity)) (by positivity) ?_
          unfold gam; positivity
      _ = ku * kv * kz * ((2 + t w 1) / 8) * ((2 * ((j - i : ℕ) : ℝ) + 1 + Λ * w) / i)
          * (t w (i - 1) * t w (j - i)) := by unfold gam; field_simp
      _ ≤ C * (t w (i - 1) * t w (j - i)) := by
          rw [hC]
          gcongr
          rw [div_le_iff₀ (by linarith)]
          nlinarith
  obtain ⟨n, rfl⟩ : ∃ n, j = n + 1 := ⟨j - 1, by omega⟩
  have hl := lapse w hw n
  refine (norm_sum_le _ _).trans ((sum_le_sum hterm).trans ?_)
  rw [← mul_sum, sum_Icc_shift n (fun a b => t w a * t w b), Nat.add_sub_cancel]
  calc C * ∑ k ∈ range (n + 1), t w k * t w (n - k) ≤ C * ((2 + t w 1) * t w n) := by gcongr
    _ = _ := by rw [hC]; ring

/-- /64 in place of /8: false at j = 0, w = 0, u = v = z = t 0, k = 1, 1/8 against 25/256. -/
theorem wrong_sd_le (w : ℝ) (hw : w ^ 2 ≤ 20) {u v z : ℕ → ℂ} {ku kv kz : ℝ} {j : ℕ}
    (hu : ∀ l ≤ j, ‖u l‖ ≤ ku * t w l) (hv : ∀ l ≤ j, ‖v l‖ ≤ kv * t w l)
    (hz : ∀ l ≤ j, ‖z l‖ ≤ kz * t w l) (hku : 0 ≤ ku) (hkv : 0 ≤ kv) (hkz : 0 ≤ kz) :
    ‖∑ i ∈ Icc 1 (j + 1), lapG u v i * z (j + 1 - i)‖ ≤ ku * kv * kz * ((2 + t w 1) ^ 2 / 64) * t w j := by
  set C := ku * kv * kz * ((2 + t w 1) / 8) with hC
  have hC0 : 0 ≤ C := by have := t_pos w 1; positivity
  have hterm : ∀ i ∈ Icc 1 (j + 1), ‖lapG u v i * z (j + 1 - i)‖ ≤ C * (t w (i - 1) * t w (j + 1 - i)) := by
    intro i hi
    obtain ⟨hi1, hij⟩ := mem_Icc.1 hi
    have hg := norm_lapG_le w hw hi1 (fun l hl => hu l (by omega)) (fun l hl => hv l (by omega)) hku hkv
    have hzz := hz (j + 1 - i) (by omega)
    have hi' : (1 : ℝ) ≤ i := by exact_mod_cast hi1
    have ht1 := t_pos w (i - 1)
    have ht2 := t_pos w (j + 1 - i)
    have ht0 := t_pos w 1
    rw [norm_mul]
    calc ‖lapG u v i‖ * ‖z (j + 1 - i)‖ ≤ (ku * kv * (gam (t w 1) * t w (i - 1) / i) / 3) * (kz * t w (j + 1 - i)) :=
          mul_le_mul hg hzz (norm_nonneg _) (by unfold gam; positivity)
      _ = C * (1 / i) * (t w (i - 1) * t w (j + 1 - i)) := by rw [hC]; unfold gam; field_simp
      _ ≤ C * 1 * (t w (i - 1) * t w (j + 1 - i)) := by
          gcongr
          rw [div_le_iff₀ (by linarith)]; linarith
      _ = C * (t w (i - 1) * t w (j + 1 - i)) := by ring
  have hl := lapse w hw j
  refine (norm_sum_le _ _).trans ((sum_le_sum hterm).trans ?_)
  rw [← mul_sum, sum_Icc_shift j (fun a b => t w a * t w b)]
  calc C * ∑ k ∈ range (j + 1), t w k * t w (j - k) ≤ C * ((2 + t w 1) * t w j) := by gcongr
    _ = _ := by rw [hC]; ring

/-- twice the sum: false at f = 1, ν = 3, μ = 1, where trip has 3 elements, 3 against 6. -/
theorem wrong_sum_adm_eq (nu mu : ℝ) (p : ℂ) (f : Fin 3 → Fin 3 → Fin 3 → ℂ) :
    (∑ a, ∑ b, ∑ c, if (M3 mu p).adm nu a b c then f a b c else 0) = (2 : ℂ) * ∑ τ ∈ trip nu mu, f τ.1 τ.2.1 τ.2.2 := by
  simp only [trip, sum_filter, Fintype.sum_prod_type]
  refine sum_congr rfl fun a _ => sum_congr rfl fun b _ => sum_congr rfl fun c _ => ?_
  have h := adm_M3 nu mu p a b c
  rw [mem_trip] at h
  split_ifs with h1 h2 h2
  · rfl
  · exact absurd (h.1 h1) h2
  · exact absurd (h.2 h2) h1
  · rfl

/-- half the bound: false at f = 1, B = 1, ν = 3, μ = 1, 3 against 3/2. -/
theorem wrong_norm_sum_adm_le (nu mu : ℝ) (p : ℂ) (f : Fin 3 → Fin 3 → Fin 3 → ℂ) {B : ℝ}
    (hf : ∀ τ ∈ trip nu mu, ‖f τ.1 τ.2.1 τ.2.2‖ ≤ B) :
    ‖∑ a, ∑ b, ∑ c, if (M3 mu p).adm nu a b c then f a b c else 0‖ ≤ (trip nu mu).card * B / 2 := by
  rw [sum_adm_eq]
  refine (norm_sum_le _ _).trans ((sum_le_card_nsmul _ _ _ hf).trans ?_)
  rw [nsmul_eq_mul]

/-- 2j − 2 in place of 2j − 1: false at w = 0, j = 1, ν = 3, μ = 1, p = 1, P = 1, where Ss = −3/8 against 0. -/
theorem wrong_Ss_M3_le (w : ℝ) (hw0 : 0 ≤ w) (hw : w ^ 2 ≤ 20) {nu mu P : ℝ} (p : ℂ) (hnu : 3 ≤ nu)
    (hmu : |mu| ≤ nu + 2) {j : ℕ} (hj : 1 ≤ j) (hP : ∀ l ≤ j + 1, ‖rho w mu nu l‖ ≤ P) :
    ‖Ss (M3 mu p) w nu j‖ ≤ (trip nu mu).card * (‖p‖ * P * ‖T w nu (j + 1)‖ / t w (j + 1)
      * ((2 + t w 1) ^ 2 / 8) * (2 * j - 2 + (nu + 2) * w) * t w (j - 1)) := by
  have hnu1 : 1 ≤ |nu| := by rw [abs_of_nonneg (by linarith)]; linarith
  have hP0 : 0 ≤ P := (norm_nonneg _).trans (hP 0 (Nat.zero_le _))
  set K := ‖p‖ * P * ‖T w nu (j + 1)‖ / t w (j + 1) with hK
  have hK0 : 0 ≤ K := by have := t_pos w (j + 1); positivity
  have hlab : ∀ i, |lab mu i| ≤ nu + 2 := by
    intro i; fin_cases i <;> simp [lab] <;> linarith
  have hX : ∀ i, ∀ l ≤ j + 1, ‖X w mu p i l‖ ≤ K ^ deg i * t w l :=
    fun i l hl => norm_X_le w nu mu P p hnu1 hP i hl
  refine norm_sum_adm_le nu mu p (fun a b c => ∑ i ∈ Icc 1 j, lapG (X w mu p a) (X w mu p b) i
    * ((2 * ((j - i : ℕ) : ℂ) + 1 + lab mu c * w * I) * X w mu p c (j - i))) fun τ hτ => ?_
  have h := ss_le w hw0 hw hj (fun l hl => hX τ.1 l (by omega)) (fun l hl => hX τ.2.1 l (by omega))
    (fun l hl => hX τ.2.2 l (by omega)) (pow_nonneg hK0 _) (pow_nonneg hK0 _) (pow_nonneg hK0 _) (hlab τ.2.2)
  rw [← pow_add, ← pow_add, (mem_trip.1 hτ).2, pow_one] at h
  exact h

/-- /64 in place of /8: false at j = 0, w = 0, ν = 3, μ = 1, p = 1, P = 1, where ‖Sd‖ = 3/8 against 75/256. -/
theorem wrong_Sd_M3_le (w : ℝ) (hw : w ^ 2 ≤ 20) {nu mu P : ℝ} (p : ℂ) (hnu : 3 ≤ nu) {j : ℕ}
    (hP : ∀ l ≤ j + 1, ‖rho w mu nu l‖ ≤ P) :
    ‖Sd (M3 mu p) w nu j‖ ≤ (trip nu mu).card * (‖p‖ * P * ‖T w nu (j + 1)‖ / t w (j + 1)
      * ((2 + t w 1) ^ 2 / 64) * t w j) := by
  have hnu1 : 1 ≤ |nu| := by rw [abs_of_nonneg (by linarith)]; linarith
  have hP0 : 0 ≤ P := (norm_nonneg _).trans (hP 0 (Nat.zero_le _))
  set K := ‖p‖ * P * ‖T w nu (j + 1)‖ / t w (j + 1) with hK
  have hK0 : 0 ≤ K := by have := t_pos w (j + 1); positivity
  have hX : ∀ i, ∀ l ≤ j + 1, ‖X w mu p i l‖ ≤ K ^ deg i * t w l :=
    fun i l hl => norm_X_le w nu mu P p hnu1 hP i hl
  refine norm_sum_adm_le nu mu p (fun a b c => ∑ i ∈ Icc 1 (j + 1), lapG (X w mu p a) (X w mu p b) i
    * X w mu p c (j + 1 - i)) fun τ hτ => ?_
  have h := sd_le w hw (j := j) (fun l hl => hX τ.1 l (by omega)) (fun l hl => hX τ.2.1 l (by omega))
    (fun l hl => hX τ.2.2 l (by omega)) (pow_nonneg hK0 _) (pow_nonneg hK0 _) (pow_nonneg hK0 _)
  rw [← pow_add, ← pow_add, (mem_trip.1 hτ).2, pow_one] at h
  exact h

/-- 1 in place of 0: false at every M. -/
theorem wrong_Ss_zero {ι : Type*} [Fintype ι] (M : Inputs ι) (w nu : ℝ) : Ss M w nu 0 = 1 := by
  simp only [Ss, Finset.Icc_eq_empty (show ¬ (1 : ℕ) ≤ 0 by norm_num), sum_empty, ite_self, sum_const_zero]

/-- < in place of ≤: false at i = 0, ‖−i‖ = 1. -/
theorem wrong_norm_amp_le (p : ℂ) (hp : ‖p‖ ≤ 1) (i : Fin 3) : ‖amp p i‖ < 1 := by
  fin_cases i <;> simp [amp, hp]

/-- 8B in place of 9B: false at f = 1, B = 1. -/
theorem wrong_norm_sum33_le (f : Fin 3 → Fin 3 → ℂ) {B : ℝ} (h : ∀ a b, ‖f a b‖ ≤ B) : ‖∑ a, ∑ b, f a b‖ ≤ 8 * B := by
  refine (norm_sum_le _ _).trans ?_
  calc ∑ a, ‖∑ b, f a b‖ ≤ ∑ _a : Fin 3, ∑ _b : Fin 3, B :=
        sum_le_sum fun a _ => (norm_sum_le _ _).trans (sum_le_sum fun b _ => h a b)
    _ = 9 * B := by simp only [sum_const, card_univ, Fintype.card_fin, nsmul_eq_mul]; push_cast; ring

/-- 1/4 in place of 9/4: false at ν = μ = 3, p = 1, r = 2, where F2 = 1/2. -/
theorem wrong_norm_F2_le (nu mu : ℝ) (p : ℂ) (hp : ‖p‖ ≤ 1) (r : Fin 3) : ‖(M3 mu p).F2 nu r‖ ≤ 1 / 4 := by
  have h := norm_sum33_le (fun a b => if (M3 mu p).ok ((M3 mu p).g a + (M3 mu p).g b + (M3 mu p).g r) = true
      ∧ (M3 mu p).lam a + (M3 mu p).lam b = nu - (M3 mu p).lam r then (M3 mu p).d a * (M3 mu p).d b / 4 else 0)
    (B := 1 / 4) fun a b => by
      split_ifs
      · rw [norm_div, norm_mul, show ‖(4 : ℂ)‖ = 4 by simp]
        gcongr
        exact (mul_le_mul (norm_amp_le p hp a) (norm_amp_le p hp b) (norm_nonneg _) zero_le_one).trans (by norm_num)
      · simp
  exact h.trans (by norm_num)

/-- 1/(4w) in place of 9/(4w): false at ν = μ = 2, p = 1, r = 0, w = 1, where ‖E‖ = 1/2. -/
theorem wrong_norm_E_le (w nu mu : ℝ) (hw : 0 < w) (p : ℂ) (hp : ‖p‖ ≤ 1) (r : Fin 3)
    (hgap : (M3 mu p).lam r ≠ nu → 1 ≤ |nu - (M3 mu p).lam r|) : ‖E (M3 mu p) w nu r‖ ≤ 1 / (4 * w) := by
  have hF := norm_F2_le nu mu p hp r
  unfold E
  split_ifs with h
  · rw [norm_zero]; positivity
  · have hg := hgap fun h' => h (by rw [h', sub_self])
    have hn : ‖(I * (nu - (M3 mu p).lam r) * w : ℂ)‖ = |nu - (M3 mu p).lam r| * w := by
      rw [norm_mul, norm_mul, Complex.norm_I, one_mul, ← Complex.ofReal_sub, Complex.norm_real, Complex.norm_real,
        Real.norm_eq_abs, Real.norm_eq_abs, abs_of_pos hw]
    rw [norm_div, norm_neg, hn, div_le_div_iff₀ (by positivity) (by positivity)]
    nlinarith [mul_le_mul_of_nonneg_right hF hw.le, mul_le_mul_of_nonneg_right hg hw.le]

/-- 2 in place of 1: false at ν = 3, μ = 2, r = 2. -/
theorem wrong_gap_lab (nu mu : ℝ) (p : ℂ) (hnu : 3 ≤ nu) (hgap : mu ≠ nu → 1 ≤ |nu - mu|) (r : Fin 3) :
    (M3 mu p).lam r ≠ nu → 2 ≤ |nu - (M3 mu p).lam r| := by
  intro h
  fin_cases r
  · show 1 ≤ |nu - 1|; rw [abs_of_nonneg (by linarith)]; linarith
  · show 1 ≤ |nu - -1|; rw [abs_of_nonneg (by linarith)]; linarith
  · exact hgap h

/-- 2d in place of d: false at d = 1, l = 0. -/
theorem wrong_Xf_div (d : ℂ) (w lam nu : ℝ) (l : ℕ) : Xf d w lam l / T w nu l = 2 * d * rho w lam nu l := by
  rw [Xf, rho, mul_div_assoc]

/-- < in place of ≤: false at P = 1, N = l = 0, ν = 1, where ρ_0 = 1. -/
theorem wrong_rho_lab_le (w nu mu P : ℝ) (hnu : 1 ≤ nu) (hP1 : 1 ≤ P) {N : ℕ} (hP : ∀ l ≤ N, ‖rho w mu nu l‖ ≤ P)
    (i : Fin 3) {l : ℕ} (hl : l ≤ N) : ‖rho w (lab mu i) nu l‖ < P := by
  have hn : |nu| = nu := abs_of_nonneg (by linarith)
  fin_cases i
  · exact (B2_le_one w _ nu (by simp [lab, hn]; linarith) l).trans hP1
  · exact (B2_le_one w _ nu (by simp [lab, hn]; linarith) l).trans hP1
  · exact hP l hl

/-- 1/(2b) in place of 1/b: false at z = i, b = 1. -/
theorem wrong_norm_inv_le_of_im (z : ℂ) {b : ℝ} (hb : 0 < b) (h : z.im = b) : ‖z⁻¹‖ ≤ 1 / (2 * b) := by
  have hle := Complex.abs_im_le_norm z
  rw [h, abs_of_pos hb] at hle
  rw [norm_inv, one_div]
  exact inv_anti₀ hb hle

/-- 9P/(2w²) in place of 9P/(2w): false at ν = μ = 3, p = 1, P = 1, w = 100, j = 0, r = 2, where the term is ψ's, about
1/(3w). -/
theorem wrong_norm_term_le (w nu mu P : ℝ) (hw : 0 < w) (hnu : 3 ≤ nu) (p : ℂ) (hp : ‖p‖ ≤ 1) (hP1 : 1 ≤ P)
    (hgap : mu ≠ nu → 1 ≤ |nu - mu|) {j : ℕ} (hP : ∀ l ≤ j + 1, ‖rho w mu nu l‖ ≤ P) (r : Fin 3) :
    ‖E (M3 mu p) w nu r * Xf ((M3 mu p).d r) w ((M3 mu p).lam r) (j + 1) / T w nu (j + 1)
        - E (M3 mu p) w nu r * Xf ((M3 mu p).d r) w ((M3 mu p).lam r) j / T w nu j
        + (if (M3 mu p).lam r = nu then (M3 mu p).F2 nu r / 2 * (M3 mu p).d r
            * (((j : ℂ) + alpha w nu)⁻¹ + ((j : ℂ) + beta w nu)⁻¹) else 0)‖ ≤ 9 * P / (2 * w * w) := by
  have hF := norm_F2_le nu mu p hp r
  have hd : ‖(M3 mu p).d r‖ ≤ 1 := norm_amp_le p hp r
  have hρ : ∀ l ≤ j + 1, ‖rho w ((M3 mu p).lam r) nu l‖ ≤ P :=
    fun l hl => rho_lab_le w nu mu P (by linarith) hP1 hP r hl
  by_cases h : (M3 mu p).lam r = nu
  · have hE : E (M3 mu p) w nu r = 0 := by simp [E, h]
    simp only [hE, zero_mul, zero_div, sub_zero, zero_add, h, ↓reduceIte]
    have hνw : 0 < nu * w := mul_pos (by linarith) hw
    have ha : ‖((j : ℂ) + alpha w nu)⁻¹‖ ≤ 2 / (nu * w) := by
      have := norm_inv_le_of_im ((j : ℂ) + alpha w nu) (b := nu * w / 2) (by positivity) (by simp [alpha])
      rwa [one_div_div] at this
    have hb : ‖((j : ℂ) + beta w nu)⁻¹‖ ≤ 2 / (nu * w) := by
      have := norm_inv_le_of_im ((j : ℂ) + beta w nu) (b := nu * w / 2) (by positivity) (by simp [beta])
      rwa [one_div_div] at this
    calc _ = ‖(M3 mu p).F2 nu r‖ / 2 * ‖(M3 mu p).d r‖
          * ‖((j : ℂ) + alpha w nu)⁻¹ + ((j : ℂ) + beta w nu)⁻¹‖ := by
          rw [norm_mul, norm_mul, norm_div, show ‖(2 : ℂ)‖ = 2 by simp]
      _ ≤ 9 / 4 / 2 * 1 * (2 / (nu * w) + 2 / (nu * w)) := by
          gcongr
          exact (norm_add_le _ _).trans (add_le_add ha hb)
      _ = 9 / (2 * w) * (1 / nu) := by field_simp; ring
      _ ≤ 9 / (2 * w) * P := by
          gcongr
          rw [div_le_iff₀ (by linarith)]; nlinarith
      _ = 9 * P / (2 * w) := by ring
  · have hE := norm_E_le w nu mu hw p hp r (gap_lab nu mu p hnu hgap r)
    simp only [h, ↓reduceIte, add_zero]
    have h9 : 0 ≤ 9 / (4 * w) := div_nonneg (by norm_num) (by linarith)
    rw [mul_div_assoc, mul_div_assoc, Xf_div, Xf_div]
    refine (norm_sub_le _ _).trans ?_
    rw [norm_mul, norm_mul, norm_mul, norm_mul]
    calc ‖E (M3 mu p) w nu r‖ * (‖(M3 mu p).d r‖ * ‖rho w ((M3 mu p).lam r) nu (j + 1)‖)
          + ‖E (M3 mu p) w nu r‖ * (‖(M3 mu p).d r‖ * ‖rho w ((M3 mu p).lam r) nu j‖)
        ≤ 9 / (4 * w) * (1 * P) + 9 / (4 * w) * (1 * P) :=
          add_le_add (mul_le_mul hE (mul_le_mul hd (hρ _ le_rfl) (norm_nonneg _) zero_le_one)
              (by positivity) h9)
            (mul_le_mul hE (mul_le_mul hd (hρ _ (by omega)) (norm_nonneg _) zero_le_one) (by positivity) h9)
      _ = 9 * P / (2 * w) := by field_simp; ring

/-- 27P/(2w²) in place of 27P/(2w): false at ν = μ = 3, p = 1, P = 1, w = 100, j = 0, where the sum is about 2/(3w)
(`norm_term_le`'s point). -/
theorem wrong_norm_Dsum_le (w nu mu P : ℝ) (hw : 0 < w) (hnu : 3 ≤ nu) (p : ℂ) (hp : ‖p‖ ≤ 1) (hP1 : 1 ≤ P)
    (hgap : mu ≠ nu → 1 ≤ |nu - mu|) {j : ℕ} (hP : ∀ l ≤ j + 1, ‖rho w mu nu l‖ ≤ P) :
    ‖∑ r, (E (M3 mu p) w nu r * Xf ((M3 mu p).d r) w ((M3 mu p).lam r) (j + 1) / T w nu (j + 1)
        - E (M3 mu p) w nu r * Xf ((M3 mu p).d r) w ((M3 mu p).lam r) j / T w nu j
        + (if (M3 mu p).lam r = nu then (M3 mu p).F2 nu r / 2 * (M3 mu p).d r
            * (((j : ℂ) + alpha w nu)⁻¹ + ((j : ℂ) + beta w nu)⁻¹) else 0))‖ ≤ 27 * P / (2 * w * w) := by
  refine (norm_sum_le _ _).trans ((sum_le_card_nsmul _ _ _ fun r _ =>
    norm_term_le w nu mu P hw hnu p hp hP1 hgap hP r).trans (le_of_eq ?_))
  rw [card_univ, Fintype.card_fin, nsmul_eq_mul]; push_cast; ring

/-- < in place of ≤: false at w = ν = 0. -/
theorem wrong_c2_nonneg (w nu : ℝ) (hw : 0 ≤ w) (hnu : 0 ≤ nu) : 0 < c2 w nu := by unfold c2; positivity

/-- without νw: false at w = ν = 1, j = 0, √5/4 against 1/2. -/
theorem wrong_norm_cj_le (w nu j : ℝ) (hw : 0 ≤ w) (hnu : 0 ≤ nu) (hj : 0 ≤ j) :
    ‖cj w nu j‖ ≤ (2 * j + 2) / (4 * (j + 1)) := by
  have hn : ‖(2 * j + 2 + nu * w * I : ℂ)‖ ≤ 2 * j + 2 + nu * w := by
    refine (norm_add_le _ _).trans (le_of_eq ?_)
    rw [show (2 * j + 2 : ℂ) = ((2 * j + 2 : ℝ) : ℂ) by push_cast; ring,
      show (nu * w * I : ℂ) = ((nu * w : ℝ) : ℂ) * I by push_cast; ring, norm_mul, Complex.norm_I,
      Complex.norm_real, Complex.norm_real, Real.norm_of_nonneg (by positivity),
      Real.norm_of_nonneg (by positivity)]
    ring
  have hd : ‖(4 * (j + 1) : ℂ)‖ = 4 * (j + 1) := by
    rw [show (4 * (j + 1) : ℂ) = ((4 * (j + 1) : ℝ) : ℂ) by push_cast; ring, Complex.norm_real,
      Real.norm_of_nonneg (by positivity)]
  rw [cj, norm_div, hd]
  gcongr

/-- 5/4 in place of 4/3: false at w = ν = n = 0, c = 1/2, where the left side is 4/3. -/
theorem wrong_arith_succ (w nu : ℝ) (hw : 0 ≤ w) (hnu : 0 ≤ nu) (n : ℕ) {c : ℝ}
    (hc : c ≤ (2 * ((n + 1 : ℕ) : ℝ) + 2 + nu * w) / (4 * (((n + 1 : ℕ) : ℝ) + 1))) :
    (c * (2 * ((n + 1 : ℕ) : ℝ) - 1 + (nu + 2) * w) * t w n + t w (n + 1)) / t w (n + 2)
      ≤ 5 / 4 + c2 w nu * (1 / ((n : ℝ) + 1 / 2) - 1 / ((n : ℝ) + 1 / 2 + 1)) := by
  have hn0 : (0 : ℝ) ≤ n := Nat.cast_nonneg n
  have hr0 : (n : ℝ) + 1 / 2 ≤ r w n := r_ge w n
  have hr1 : (n : ℝ) + 1 / 2 + 1 ≤ r w (n + 1) := by have := r_ge w (n + 1); push_cast at this; linarith
  have hc2 := c2_nonneg w nu hw hnu
  have htn := t_pos w n
  have ht2 : t w (n + 2) = t w n * r w n * r w (n + 1) := by rw [t_succ, t_succ]
  have ht1 : t w (n + 1) = t w n * r w n := t_succ w n
  have hj : ((n + 1 : ℕ) : ℝ) = (n + 1 / 2) + 1 / 2 := by push_cast; ring
  rw [hj] at hc ⊢
  set x : ℝ := (n : ℝ) + 1 / 2 with hx
  have hx0 : 1 / 2 ≤ x := by linarith
  have hB0 : 0 ≤ 2 * x + (nu + 2) * w := by positivity
  have hcb : c * (2 * (x + 1 / 2) - 1 + (nu + 2) * w) ≤ x + c2 w nu := by
    have hpos : 0 < 4 * (x + 1 / 2 + 1) := by linarith
    have e : 2 * (x + 1 / 2) - 1 + (nu + 2) * w = 2 * x + (nu + 2) * w := by ring
    rw [e]
    calc c * (2 * x + (nu + 2) * w)
        ≤ (2 * (x + 1 / 2) + 2 + nu * w) / (4 * (x + 1 / 2 + 1)) * (2 * x + (nu + 2) * w) :=
          mul_le_mul_of_nonneg_right hc hB0
      _ ≤ x + c2 w nu := by
          rw [div_mul_eq_mul_div, div_le_iff₀ hpos]
          unfold c2
          nlinarith [mul_nonneg hnu hw, mul_nonneg (mul_nonneg (mul_nonneg hnu (by linarith : (0 : ℝ) ≤ nu + 2))
            (sq_nonneg w)) (by linarith : (0 : ℝ) ≤ x - 1 / 2)]
  have hr0' : 0 < r w n := r_pos w n
  have hr1' : 0 < r w (n + 1) := r_pos w (n + 1)
  have e : (c * (2 * (x + 1 / 2) - 1 + (nu + 2) * w) * t w n + t w (n + 1)) / t w (n + 2)
      = c * (2 * (x + 1 / 2) - 1 + (nu + 2) * w) / (r w n * r w (n + 1)) + 1 / r w (n + 1) := by
    rw [ht2, ht1]; field_simp
  rw [e]
  have h1 : c * (2 * (x + 1 / 2) - 1 + (nu + 2) * w) / (r w n * r w (n + 1)) ≤ (x + c2 w nu) / (x * (x + 1)) :=
    div_le_div₀ (by positivity) hcb (by positivity) (mul_le_mul hr0 hr1 (by positivity) hr0'.le)
  have h2 : 1 / r w (n + 1) ≤ 1 / (x + 1) := one_div_le_one_div_of_le (by positivity) hr1
  have key : (x + c2 w nu) / (x * (x + 1)) + 1 / (x + 1) = 2 / (x + 1) + c2 w nu * (1 / x - 1 / (x + 1)) := by
    field_simp; ring
  have h3 : 2 / (x + 1) ≤ 4 / 3 := by rw [div_le_div_iff₀ (by linarith) (by norm_num)]; linarith
  linarith

/-- 10⁶ times the left side: false at w = ω, ν = 3, μ = 1, p = 1, P = 1 (`B2_le_one`), n = 0, where |ΔR_1| = 0.0105323
(`check_head_arb.py`), 10532 against 859.6 (`mutpoints.py`). -/
theorem wrong_dR_succ_le (w : ℝ) (hw : 0 < w) (hw2 : w ^ 2 ≤ 20) {nu mu P : ℝ} (p : ℂ) (hp : ‖p‖ ≤ 1) (hnu : 3 ≤ nu)
    (hmu : |mu| ≤ nu + 2) (hgap : mu ≠ nu → 1 ≤ |nu - mu|) (hP1 : 1 ≤ P) {n : ℕ}
    (hP : ∀ l ≤ n + 1 + 1, ‖rho w mu nu l‖ ≤ P) :
    1000000 * ‖dR (M3 mu p) w nu (n + 1)‖ ≤ (trip nu mu).card * P * ((2 + t w 1) ^ 2 / 8)
        * (4 / 3 + c2 w nu * (1 / ((n : ℝ) + 1 / 2) - 1 / ((n : ℝ) + 1 / 2 + 1))) + 27 * P / (2 * w) := by
  have hnu0 : 0 ≤ nu := by linarith
  have hw0 := hw.le
  have hTN : 0 < ‖T w nu (n + 1 + 1)‖ := norm_pos_iff.2 (T_ne w nu _)
  have htN := t_pos w (n + 1 + 1)
  have hSs := Ss_M3_le w hw0 hw2 p hnu hmu (j := n + 1) (by omega) hP
  have hSd := Sd_M3_le w hw2 p hnu (j := n + 1) hP
  have hc := norm_cj_le w nu ((n + 1 : ℕ) : ℝ) hw0 hnu0 (Nat.cast_nonneg _)
  have hA := arith_succ w nu hw0 hnu0 n hc
  have hD := norm_Dsum_le w nu mu P hw hnu p hp hP1 hgap hP
  rw [Nat.add_sub_cancel] at hSs
  rw [dR_eq]
  refine (norm_add_le _ _).trans (add_le_add ?_ hD)
  rw [norm_div, norm_neg]
  have hN : (0 : ℝ) ≤ (trip nu mu).card := Nat.cast_nonneg _
  have hP0 : 0 ≤ P := by linarith
  have hA0 : 0 ≤ (2 + t w 1) ^ 2 / 8 := by positivity
  have hB0 : 0 ≤ 2 * ((n + 1 : ℕ) : ℝ) - 1 + (nu + 2) * w := by push_cast; nlinarith
  have hcn := norm_nonneg (cj w nu ((n + 1 : ℕ) : ℝ))
  calc ‖cj w nu ((n + 1 : ℕ) : ℝ) * Ss (M3 mu p) w nu (n + 1) + Sd (M3 mu p) w nu (n + 1)‖ / ‖T w nu (n + 1 + 1)‖
      ≤ (‖cj w nu ((n + 1 : ℕ) : ℝ)‖ * ‖Ss (M3 mu p) w nu (n + 1)‖ + ‖Sd (M3 mu p) w nu (n + 1)‖)
          / ‖T w nu (n + 1 + 1)‖ := by
        gcongr
        exact (norm_add_le _ _).trans (by rw [norm_mul])
    _ ≤ (‖cj w nu ((n + 1 : ℕ) : ℝ)‖ * ((trip nu mu).card * (‖p‖ * P * ‖T w nu (n + 1 + 1)‖ / t w (n + 1 + 1)
          * ((2 + t w 1) ^ 2 / 8) * (2 * ((n + 1 : ℕ) : ℝ) - 1 + (nu + 2) * w) * t w n))
        + (trip nu mu).card * (‖p‖ * P * ‖T w nu (n + 1 + 1)‖ / t w (n + 1 + 1)
          * ((2 + t w 1) ^ 2 / 8) * t w (n + 1))) / ‖T w nu (n + 1 + 1)‖ := by
        gcongr
    _ = (trip nu mu).card * ‖p‖ * P * ((2 + t w 1) ^ 2 / 8)
          * ((‖cj w nu ((n + 1 : ℕ) : ℝ)‖ * (2 * ((n + 1 : ℕ) : ℝ) - 1 + (nu + 2) * w) * t w n + t w (n + 1))
            / t w (n + 2)) := by
        field_simp
    _ ≤ (trip nu mu).card * 1 * P * ((2 + t w 1) ^ 2 / 8)
          * (4 / 3 + c2 w nu * (1 / ((n : ℝ) + 1 / 2) - 1 / ((n : ℝ) + 1 / 2 + 1))) := by
        have hX0 : 0 ≤ (‖cj w nu ((n + 1 : ℕ) : ℝ)‖ * (2 * ((n + 1 : ℕ) : ℝ) - 1 + (nu + 2) * w) * t w n
            + t w (n + 1)) / t w (n + 2) := by
          have := t_pos w n; have := t_pos w (n + 1); have := t_pos w (n + 2); positivity
        gcongr
    _ = _ := by ring

/-- 10³ times the left side: false at w = ω, ν = 3, μ = 1, p = 1, P = 1 (`B2_le_one`), where |ΔR_0| = 0.0857722
(`check_head_arb.py`), 85.77 against 32.93 (`mutpoints.py`). -/
theorem wrong_dR_zero_le (w : ℝ) (hw : 0 < w) (hw2 : w ^ 2 ≤ 20) {nu mu P : ℝ} (p : ℂ) (hp : ‖p‖ ≤ 1) (hnu : 3 ≤ nu)
    (hgap : mu ≠ nu → 1 ≤ |nu - mu|) (hP1 : 1 ≤ P) (hP : ∀ l ≤ 0 + 1, ‖rho w mu nu l‖ ≤ P) :
    1000 * ‖dR (M3 mu p) w nu 0‖ ≤ (trip nu mu).card * P * ((2 + t w 1) ^ 2 / 8) * 2 + 27 * P / (2 * w) := by
  have hTN : 0 < ‖T w nu (0 + 1)‖ := norm_pos_iff.2 (T_ne w nu _)
  have hSd := Sd_M3_le w hw2 p hnu (j := 0) hP
  have hD := norm_Dsum_le w nu mu P hw hnu p hp hP1 hgap hP
  have ht1 : 1 / 2 ≤ t w 1 := by rw [t_one]; have := r_ge w 0; push_cast at this; linarith
  rw [dR_eq, Ss_zero, mul_zero, zero_add]
  refine (norm_add_le _ _).trans (add_le_add ?_ hD)
  rw [norm_div, norm_neg, t_zero] at *
  have hN : (0 : ℝ) ≤ (trip nu mu).card := Nat.cast_nonneg _
  have hP0 : 0 ≤ P := by linarith
  calc ‖Sd (M3 mu p) w nu 0‖ / ‖T w nu (0 + 1)‖
      ≤ (trip nu mu).card * (‖p‖ * P * ‖T w nu (0 + 1)‖ / t w (0 + 1) * ((2 + t w 1) ^ 2 / 8) * 1)
          / ‖T w nu (0 + 1)‖ := by gcongr
    _ = (trip nu mu).card * ‖p‖ * P * ((2 + t w 1) ^ 2 / 8) * (1 / t w 1) := by
        have := t_pos w 1; field_simp
    _ ≤ (trip nu mu).card * 1 * P * ((2 + t w 1) ^ 2 / 8) * 2 := by
        gcongr
        rw [div_le_iff₀ (by linarith)]; linarith
    _ = _ := by ring

/-- 10³ times the left side: false at w = ω, ν = 3, μ = 1, p = 1, P = 1 (`B2_le_one`), n = 0, where the sum is |ΔR_0| =
0.0857722 (`check_head_arb.py`), 85.77 against 32.93 (`mutpoints.py`). -/
theorem wrong_sum_dR_le (w : ℝ) (hw : 0 < w) (hw2 : w ^ 2 ≤ 20) {nu mu P : ℝ} (p : ℂ) (hp : ‖p‖ ≤ 1) (hnu : 3 ≤ nu)
    (hmu : |mu| ≤ nu + 2) (hgap : mu ≠ nu → 1 ≤ |nu - mu|) (hP1 : 1 ≤ P) (hP : ∀ l, ‖rho w mu nu l‖ ≤ P)
    (n : ℕ) :
    1000 * (∑ j ∈ range (n + 1), ‖dR (M3 mu p) w nu j‖)
      ≤ (trip nu mu).card * P * ((2 + t w 1) ^ 2 / 8) * (2 + 4 * n / 3 + c2 w nu * (2 - 1 / ((n : ℝ) + 1 / 2)))
        + (n + 1) * (27 * P / (2 * w)) := by
  induction n with
  | zero =>
    rw [sum_range_one]
    refine (dR_zero_le w hw hw2 p hp hnu hgap hP1 fun l _ => hP l).trans (le_of_eq ?_)
    push_cast; ring
  | succ n ih =>
    rw [sum_range_succ]
    refine (add_le_add ih (dR_succ_le w hw hw2 p hp hnu hmu hgap hP1 fun l _ => hP l)).trans (le_of_eq ?_)
    push_cast; ring

end

end DSS.Route3HeadB7
