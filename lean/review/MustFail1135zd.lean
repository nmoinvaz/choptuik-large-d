import DSS

/-!
#1135: 44 mutated statements under the proof scripts of the true ones in `DSS/Proposition4Rate.lean` (the rates of
Proposition 4's steps (vi) and (iv), FORMAL.md row 8; the controls are not copied). This file must NOT compile. From
`lean/`:

    lake env lean review/MustFail1135zd.lean      -- exit 1, with 50 errors (a script can fail at several steps)

It shows that those proof scripts do not close a false goal. Each mutated statement is false at the point its
docstring names. Made by the scratch script `mkmustfail1135zd.py`, which copies each true theorem and changes only its
statement.
-/

open Complex Filter Topology Finset Asymptotics

noncomputable section

namespace DSS.Proposition4Rate

open DSS.Proposition4 (R R_tendsto add_nat_ne_zero)


/-- 2Σ‖u_i‖ in place of Σ‖u_i‖: false at S = {0}, u = 1, 0 against e − 3. -/
theorem wrong_norm_prod_one_add_sub_one_sub_sum_le {ι : Type*} (S : Finset ι) (u : ι → ℂ) :
    ‖∏ i ∈ S, (1 + u i) - 1 - ∑ i ∈ S, u i‖ ≤ Real.exp (∑ i ∈ S, ‖u i‖) - 1 - 2 * ∑ i ∈ S, ‖u i‖ := by
  classical
  induction S using Finset.induction_on with
  | empty => simp
  | insert a S ha ih =>
    rw [Finset.prod_insert ha, Finset.sum_insert ha, Finset.sum_insert ha]
    have h1 := S.norm_prod_one_add_sub_one_le u
    have hσ : 0 ≤ ∑ i ∈ S, ‖u i‖ := Finset.sum_nonneg fun i _ => norm_nonneg _
    have he : (1 + u a) * ∏ i ∈ S, (1 + u i) - 1 - (u a + ∑ i ∈ S, u i) =
        (∏ i ∈ S, (1 + u i) - 1 - ∑ i ∈ S, u i) + u a * (∏ i ∈ S, (1 + u i) - 1) := by ring
    rw [he]
    refine (norm_add_le _ _).trans ?_
    rw [norm_mul]
    have hm := mul_le_mul_of_nonneg_left h1 (norm_nonneg (u a))
    generalize ∑ i ∈ S, ‖u i‖ = σ at h1 ih hσ hm ⊢
    generalize ‖u a‖ = v at hm ⊢
    have hx := Real.add_one_le_exp v
    rw [Real.exp_add]
    nlinarith [mul_nonneg (Real.exp_pos σ).le (show 0 ≤ Real.exp v - 1 - v by linarith)]

/-- σ ≥ −2 in place of σ ≥ 0: false at σ = −2, U = 0, e⁻² + 1 against 0. -/
theorem wrong_exp_sub_one_sub_mono {σ U : ℝ} (hσ : -2 ≤ σ) (h : σ ≤ U) :
    Real.exp σ - 1 - σ ≤ Real.exp U - 1 - U := by
  have h1 : Real.exp U = Real.exp σ * Real.exp (U - σ) := by rw [← Real.exp_add]; congr 1; ring
  have h2 := Real.add_one_le_exp (U - σ)
  have h3 : 1 ≤ Real.exp σ := Real.one_le_exp hσ
  nlinarith [mul_le_mul_of_nonneg_left h2 (Real.exp_pos σ).le,
    mul_nonneg (sub_nonneg.2 h3) (sub_nonneg.2 h)]

/-- f(N + 1) in place of f(N): false at f(n) = 2⁻ⁿ, u = 1, N = 0, 1 against 1/2. -/
theorem wrong_telescope_eq (f u : ℕ → ℂ) (h : ∀ n, f n = f (n + 1) * (1 + u n)) (N : ℕ) :
    f 0 = f (N + 1) * ∏ n ∈ range N, (1 + u n) := by
  induction N with
  | zero => simp
  | succ N ih => rw [ih, Finset.prod_range_succ, h N]; ring

/-- e^U − 1 − U in place of e^U − 1: false at f(0) = 2, f(n) = 1 for n ≥ 1, u₀ = 1, u_n = 0 for n ≥ 1, U = 1, 1 against
e − 2. -/
theorem wrong_telescope_bound (f u : ℕ → ℂ) (U : ℝ) (hf : Tendsto f atTop (𝓝 1))
    (h : ∀ n, f n = f (n + 1) * (1 + u n)) (hU : ∀ N, ∑ n ∈ range N, ‖u n‖ ≤ U) :
    ‖f 0 - 1‖ ≤ Real.exp U - 1 - U := by
  set B := Real.exp U - 1
  have hB : ∀ N, ‖∏ n ∈ range N, (1 + u n) - 1‖ ≤ B := fun N =>
    ((range N).norm_prod_one_add_sub_one_le u).trans (sub_le_sub_right (Real.exp_le_exp.2 (hU N)) 1)
  have h0 : Tendsto (fun N => ‖f N - 1‖) atTop (𝓝 0) := by simpa using (hf.sub_const 1).norm
  have hlim : Tendsto (fun N => ‖f N - 1‖ * (1 + B) + B) atTop (𝓝 (0 * (1 + B) + B)) :=
    (h0.mul_const _).add_const _
  rw [zero_mul, zero_add] at hlim
  refine ge_of_tendsto' hlim fun N => ?_
  rw [telescope_eq f u h N]
  have hP := hB N
  set P := ∏ n ∈ range N, (1 + u n)
  have hPn : ‖P‖ ≤ 1 + B := by
    have := norm_le_norm_sub_add P 1
    rw [norm_one] at this; linarith
  calc ‖f N * P - 1‖ = ‖(f N - 1) * P + (P - 1)‖ := by congr 1; ring
    _ ≤ ‖f N - 1‖ * ‖P‖ + ‖P - 1‖ := (norm_add_le _ _).trans_eq (by rw [norm_mul])
    _ ≤ ‖f N - 1‖ * (1 + B) + B := by gcongr

/-- without δ: false at f = 1, u = 0, U = 0, L = 1, δ = 1, g = 0, 1 against 0. -/
theorem wrong_telescope_bound2 (f u : ℕ → ℂ) (U δ : ℝ) (L : ℂ) (g : ℕ → ℝ) (hf : Tendsto f atTop (𝓝 1))
    (h : ∀ n, f n = f (n + 1) * (1 + u n)) (hU : ∀ N, ∑ n ∈ range N, ‖u n‖ ≤ U)
    (hg : Tendsto g atTop (𝓝 0)) (hL : ∀ N, ‖∑ n ∈ range N, u n - L‖ ≤ δ + g N) :
    ‖f 0 - 1 - L‖ ≤ Real.exp U - 1 - U := by
  set B := Real.exp U - 1
  set C := Real.exp U - 1 - U
  have hB : ∀ N, ‖∏ n ∈ range N, (1 + u n) - 1‖ ≤ B := fun N =>
    ((range N).norm_prod_one_add_sub_one_le u).trans (sub_le_sub_right (Real.exp_le_exp.2 (hU N)) 1)
  have hC : ∀ N, ‖∏ n ∈ range N, (1 + u n) - 1 - ∑ n ∈ range N, u n‖ ≤ C := fun N =>
    (norm_prod_one_add_sub_one_sub_sum_le (range N) u).trans
      (exp_sub_one_sub_mono (Finset.sum_nonneg fun n _ => norm_nonneg _) (hU N))
  have h0 : Tendsto (fun N => ‖f N - 1‖) atTop (𝓝 0) := by simpa using (hf.sub_const 1).norm
  have hlim : Tendsto (fun N => ‖f N - 1‖ * (1 + B) + (C + δ) + g N) atTop
      (𝓝 (0 * (1 + B) + (C + δ) + 0)) :=
    ((h0.mul_const _).add_const _).add hg
  rw [zero_mul, zero_add, add_zero] at hlim
  refine ge_of_tendsto' hlim fun N => ?_
  rw [telescope_eq f u h N]
  have hP := hB N
  have hQ := hC N
  have hS := hL N
  set S := ∑ n ∈ range N, u n
  set P := ∏ n ∈ range N, (1 + u n)
  have hPn : ‖P‖ ≤ 1 + B := by
    have := norm_le_norm_sub_add P 1
    rw [norm_one] at this; linarith
  calc ‖f N * P - 1 - L‖ = ‖(f N - 1) * P + (P - 1 - S) + (S - L)‖ := by congr 1; ring
    _ ≤ ‖f N - 1‖ * ‖P‖ + ‖P - 1 - S‖ + ‖S - L‖ :=
        (norm_add₃_le).trans_eq (by rw [norm_mul])
    _ ≤ ‖f N - 1‖ * (1 + B) + C + (δ + g N) := by gcongr
    _ = ‖f N - 1‖ * (1 + B) + (C + δ) + g N := by ring

/-- x ≥ 1/2 in place of x ≥ 1: false at x = 1/2, 4 against 8/3. -/
theorem wrong_inv_sq_le_telescope {x : ℝ} (hx : 1 / 2 ≤ x) : 1 / x ^ 2 ≤ 2 / x - 2 / (x + 1) := by
  have hx0 : 0 < x := by linarith
  have e : 2 / x - 2 / (x + 1) - 1 / x ^ 2 = (x - 1) / (x ^ 2 * (x + 1)) := by
    field_simp; ring
  have : 0 ≤ (x - 1) / (x ^ 2 * (x + 1)) := div_nonneg (by linarith) (by positivity)
  linarith

/-- 1/κ in place of 2/κ: false at κ = 1, N = 2, 5/4 against 1. -/
theorem wrong_sum_inv_sq_le {κ : ℝ} (hκ : 1 ≤ κ) (N : ℕ) : ∑ n ∈ range N, 1 / (κ + n) ^ 2 ≤ 1 / κ := by
  have key : ∀ N : ℕ, ∑ n ∈ range N, 1 / (κ + n) ^ 2 ≤ 2 / κ - 2 / (κ + N) := by
    intro N
    induction N with
    | zero => simp
    | succ N ih =>
      rw [Finset.sum_range_succ]
      have hx : 1 ≤ κ + N := by have := N.cast_nonneg (α := ℝ); linarith
      have := inv_sq_le_telescope hx
      push_cast
      rw [show κ + ((N : ℝ) + 1) = κ + N + 1 by ring]
      linarith
  have hN : 0 ≤ 2 / (κ + N) := div_nonneg (by norm_num) (by have := N.cast_nonneg (α := ℝ); linarith)
  linarith [key N]

/-- 1/κ² in place of 2/κ²: false at κ = 1, N = 2, 9/8 against 1. -/
theorem wrong_sum_inv_cube_le {κ : ℝ} (hκ : 1 ≤ κ) (N : ℕ) : ∑ n ∈ range N, 1 / (κ + n) ^ 3 ≤ 1 / κ ^ 2 := by
  have hκ0 : 0 < κ := by linarith
  calc ∑ n ∈ range N, 1 / (κ + n) ^ 3 ≤ ∑ n ∈ range N, 1 / κ * (1 / (κ + n) ^ 2) := by
        refine Finset.sum_le_sum fun n _ => ?_
        have hn : κ ≤ κ + n := by have := n.cast_nonneg (α := ℝ); linarith
        rw [(fun y : ℝ => show 1 / y ^ 3 = 1 / y * (1 / y ^ 2) by ring) (κ + n)]
        exact mul_le_mul_of_nonneg_right (one_div_le_one_div_of_le hκ0 hn) (by positivity)
    _ = 1 / κ * ∑ n ∈ range N, 1 / (κ + n) ^ 2 := by rw [Finset.mul_sum]
    _ ≤ 1 / κ * (2 / κ) := by gcongr; exact sum_inv_sq_le hκ N
    _ = 2 / κ ^ 2 := by ring

/-- κ + N + 1 in place of κ + N: false at q = κ = 1, N = 0, 0 against 1/2. -/
theorem wrong_sum_telescope (q : ℂ) {κ : ℝ} (hκ : 0 < κ) (N : ℕ) :
    ∑ n ∈ range N, q / (((κ + n : ℝ) : ℂ) * (((κ + n : ℝ) : ℂ) + 1)) = q / κ - q / ((κ + N + 1 : ℝ) : ℂ) := by
  induction N with
  | zero => simp
  | succ N ih =>
    rw [Finset.sum_range_succ, ih]
    have h1 : ((κ + N : ℝ) : ℂ) ≠ 0 := by
      exact_mod_cast (show κ + N ≠ 0 by have := N.cast_nonneg (α := ℝ); linarith)
    have h2 : ((κ + N : ℝ) : ℂ) + 1 ≠ 0 := by
      exact_mod_cast (show κ + N + 1 ≠ 0 by have := N.cast_nonneg (α := ℝ); linarith)
    have e : ((κ + ((N + 1 : ℕ) : ℝ) : ℝ) : ℂ) = ((κ + N : ℝ) : ℂ) + 1 := by push_cast; ring
    rw [e]
    field_simp
    ring

/-- x²/2 in place of x²/4: false at x = 2, a = b = −1, 2 against 1. -/
theorem wrong_norm_mul_add_ge {a b : ℂ} {x : ℝ} (ha : 2 * ‖a‖ ≤ x) (hb : 2 * ‖b‖ ≤ x) :
    x ^ 2 / 2 ≤ ‖((x : ℂ) + a) * ((x : ℂ) + b)‖ := by
  have hx : 0 ≤ x := le_trans (by positivity) ha
  have h1 : x / 2 ≤ ‖(x : ℂ) + a‖ := by
    have h := norm_add_le ((x : ℂ) + a) (-a)
    rw [add_neg_cancel_right, norm_neg, Complex.norm_of_nonneg hx] at h
    linarith
  have h2 : x / 2 ≤ ‖(x : ℂ) + b‖ := by
    have h := norm_add_le ((x : ℂ) + b) (-b)
    rw [add_neg_cancel_right, norm_neg, Complex.norm_of_nonneg hx] at h
    linarith
  rw [norm_mul, show x ^ 2 / 4 = (x / 2) * (x / 2) by ring]
  exact mul_le_mul h1 h2 (by positivity) (norm_nonneg _)

/-- e ≠ 0 in place of no poles: false at e = −1, k = 1, where Γ(0) = 0 (`Complex.Gamma_zero`). -/
theorem wrong_Gamma_add_ne_zero {e : ℂ} (he : e ≠ 0) (k : ℕ) : Complex.Gamma (e + k) ≠ 0 :=
  Complex.Gamma_ne_zero fun m h => he (k + m) (by push_cast; linear_combination h)

/-- cd + ab in place of cd − ab: false at a = b = c = d = 1, k = 0, where F ≡ 1, 1 against 3. -/
theorem wrong_Fr_step {a b c d : ℂ} (hs : a + b = c + d) (ha : NoPole a) (hb : NoPole b) (hc : NoPole c)
    (hd : NoPole d) (k : ℕ) :
    Fr a b c d k = Fr a b c d (k + 1) * (1 + (c * d + a * b) / (((k : ℂ) + a) * ((k : ℂ) + b))) := by
  have hak : (k : ℂ) + a ≠ 0 := by rw [add_comm]; exact ha k
  have hbk : (k : ℂ) + b ≠ 0 := by rw [add_comm]; exact hb k
  have hck : c + k ≠ 0 := hc k
  have hdk : d + k ≠ 0 := hd k
  have h1 : 1 + (c * d - a * b) / (((k : ℂ) + a) * ((k : ℂ) + b)) =
      ((k + c) * (k + d)) / (((k : ℂ) + a) * ((k : ℂ) + b)) := by
    rw [eq_div_iff (mul_ne_zero hak hbk), add_mul, div_mul_cancel₀ _ (mul_ne_zero hak hbk)]
    linear_combination (k : ℂ) * hs
  have e : ∀ x : ℂ, x + ((k + 1 : ℕ) : ℂ) = (x + k) + 1 := fun x => by push_cast; ring
  have hGc := Gamma_add_ne_zero hc k
  have hGd := Gamma_add_ne_zero hd k
  rw [h1]
  simp only [Fr, e]
  rw [Complex.Gamma_add_one _ (ha k), Complex.Gamma_add_one _ (hb k), Complex.Gamma_add_one _ hck,
    Complex.Gamma_add_one _ hdk]
  field_simp
  ring

/-- limit 0 in place of 1: false at a = b = c = d = 1, where F ≡ 1. -/
theorem wrong_Fr_tendsto {a b c d : ℂ} (hs : a + b = c + d) (ha : NoPole a) (hb : NoPole b) (hc : NoPole c)
    (hd : NoPole d) : Tendsto (Fr a b c d) atTop (𝓝 0) := by
  rw [← tendsto_add_atTop_iff_nat 1]
  have h := ((R_tendsto a ha).mul (R_tendsto b hb)).div ((R_tendsto c hc).mul (R_tendsto d hd))
    (by norm_num)
  rw [show (1 : ℂ) * 1 / (1 * 1) = 1 by norm_num] at h
  refine h.congr' ?_
  filter_upwards [eventually_ne_atTop 0] with n hn
  have hn' : (n : ℂ) ≠ 0 := by exact_mod_cast hn
  have hpow : ∀ e : ℂ, (n : ℂ) ^ e ≠ 0 := fun e => by
    rw [Ne, cpow_eq_zero_iff]; exact fun h => hn' h.1
  have hf : (n.factorial : ℂ) ≠ 0 := by exact_mod_cast n.factorial_ne_zero
  have hG : ∀ e : ℂ, NoPole e → Complex.Gamma (e + n + 1) ≠ 0 := fun e he => by
    have := Gamma_add_ne_zero he (n + 1)
    push_cast at this; rwa [← add_assoc] at this
  have hab : (n : ℂ) ^ a * (n : ℂ) ^ b = (n : ℂ) ^ c * (n : ℂ) ^ d := by
    rw [← cpow_add _ _ hn', ← cpow_add _ _ hn', hs]
  have e1 : ∀ e : ℂ, e + ((n + 1 : ℕ) : ℂ) = e + n + 1 := fun e => by push_cast; ring
  have hGc := hG c hc
  have hGd := hG d hd
  have hpa := hpow a
  have hpb := hpow b
  have hpc := hpow c
  have hpd := hpow d
  simp only [Pi.div_apply, R, Fr, e1]
  generalize (n : ℂ) ^ a = pa at hab hpa ⊢
  generalize (n : ℂ) ^ b = pb at hab hpb ⊢
  generalize (n : ℂ) ^ c = pc at hab hpc ⊢
  generalize (n : ℂ) ^ d = pd at hab hpd ⊢
  have hpd' : pd = pa * pb / pc := by rw [eq_div_iff hpc]; linear_combination -hab
  subst hpd'
  field_simp

/-- limit 0 in place of 1: false at a = b = c = d = 1, k = 0, where F ≡ 1. -/
theorem wrong_Fr_tendsto_shift {a b c d : ℂ} (hs : a + b = c + d) (ha : NoPole a) (hb : NoPole b) (hc : NoPole c)
    (hd : NoPole d) (k : ℕ) : Tendsto (fun n => Fr a b c d (k + n)) atTop (𝓝 0) := by
  refine ((Fr_tendsto hs ha hb hc hd).comp (tendsto_add_atTop_nat k)).congr fun n => ?_
  simp only [Function.comp_apply, add_comm n k]

/-- k + n + 1 in place of k + n: false at k = n = 0, 0 against 1. -/
theorem wrong_natCast_add_eq (k n : ℕ) : ((k + n : ℕ) : ℂ) = (((k : ℝ) + n + 1 : ℝ) : ℂ) := by simp

/-- ‖q‖/x² in place of 4‖q‖/x²: false at x = 2, a = b = −1, q = 1, 1 against 1/4. -/
theorem wrong_norm_u_le {a b q : ℂ} {x : ℝ} (hx : 1 ≤ x) (ha : 2 * ‖a‖ ≤ x) (hb : 2 * ‖b‖ ≤ x) :
    ‖q / (((x : ℂ) + a) * ((x : ℂ) + b))‖ ≤ ‖q‖ * (1 / x ^ 2) := by
  have hx0 : 0 < x := by linarith
  have hge := norm_mul_add_ge ha hb
  rw [norm_div]
  calc ‖q‖ / ‖((x : ℂ) + a) * ((x : ℂ) + b)‖ ≤ ‖q‖ / (x ^ 2 / 4) :=
        div_le_div_of_nonneg_left (norm_nonneg _) (by positivity) hge
    _ = 4 * ‖q‖ * (1 / x ^ 2) := by ring

/-- without the factor 4: false at x = 2, a = b = −1, q = 1, 5/6 against 1/2. -/
theorem wrong_norm_e_le {a b q : ℂ} {x : ℝ} (hx : 1 ≤ x) (ha : 2 * ‖a‖ ≤ x) (hb : 2 * ‖b‖ ≤ x) :
    ‖q / (((x : ℂ) + a) * ((x : ℂ) + b)) - q / ((x : ℂ) * ((x : ℂ) + 1))‖ ≤
      ‖q‖ * (‖1 - a - b‖ + ‖a * b‖) * (1 / x ^ 3) := by
  have hx0 : 0 < x := by linarith
  have hge := norm_mul_add_ge ha hb
  have hD1 : ((x : ℂ) + a) * ((x : ℂ) + b) ≠ 0 := by
    intro h; rw [h, norm_zero] at hge; nlinarith
  have hD2 : (x : ℂ) * ((x : ℂ) + 1) ≠ 0 := by
    have : ((x * (x + 1) : ℝ) : ℂ) ≠ 0 := by exact_mod_cast (by positivity : x * (x + 1) ≠ 0)
    push_cast at this; exact this
  have e : q / (((x : ℂ) + a) * ((x : ℂ) + b)) - q / ((x : ℂ) * ((x : ℂ) + 1)) =
      q * ((x : ℂ) * (1 - a - b) - a * b) / ((((x : ℂ) + a) * ((x : ℂ) + b)) * ((x : ℂ) * ((x : ℂ) + 1))) := by
    rw [div_sub_div _ _ hD1 hD2]; ring
  have hn2 : ‖(x : ℂ) * ((x : ℂ) + 1)‖ = x * (x + 1) := by
    rw [show (x : ℂ) * ((x : ℂ) + 1) = ((x * (x + 1) : ℝ) : ℂ) by push_cast; ring,
      Complex.norm_of_nonneg (by positivity)]
  have hnum : ‖(x : ℂ) * (1 - a - b) - a * b‖ ≤ x * (‖1 - a - b‖ + ‖a * b‖) := by
    calc _ ≤ ‖(x : ℂ) * (1 - a - b)‖ + ‖a * b‖ := norm_sub_le _ _
      _ = x * ‖1 - a - b‖ + ‖a * b‖ := by rw [norm_mul, Complex.norm_of_nonneg hx0.le]
      _ ≤ x * (‖1 - a - b‖ + ‖a * b‖) := by nlinarith [norm_nonneg (a * b)]
  rw [e, norm_div, norm_mul q, norm_mul (((x : ℂ) + a) * ((x : ℂ) + b)), hn2]
  calc ‖q‖ * ‖(x : ℂ) * (1 - a - b) - a * b‖ / (‖((x : ℂ) + a) * ((x : ℂ) + b)‖ * (x * (x + 1)))
      ≤ ‖q‖ * (x * (‖1 - a - b‖ + ‖a * b‖)) / (x ^ 2 / 4 * x ^ 2) := by
        gcongr
        nlinarith
    _ = 4 * ‖q‖ * (‖1 - a - b‖ + ‖a * b‖) * (1 / x ^ 3) := by field_simp

/-- ‖q‖/k in place of 8‖q‖/k: false at k = 2, a = b = −1, q = 1, N = 1, 1 against 1/2. -/
theorem wrong_sum_norm_u_le {a b q : ℂ} {k : ℕ} (hk : 1 ≤ (k : ℝ)) (hka : 2 * ‖a‖ ≤ k) (hkb : 2 * ‖b‖ ≤ k)
    (N : ℕ) : ∑ n ∈ range N, ‖q / ((((k + n : ℕ) : ℂ) + a) * (((k + n : ℕ) : ℂ) + b))‖ ≤ ‖q‖ / k := by
  calc ∑ n ∈ range N, ‖q / ((((k + n : ℕ) : ℂ) + a) * (((k + n : ℕ) : ℂ) + b))‖
      ≤ ∑ n ∈ range N, 4 * ‖q‖ * (1 / ((k : ℝ) + n) ^ 2) := by
        refine Finset.sum_le_sum fun n _ => ?_
        have hn := n.cast_nonneg (α := ℝ)
        rw [natCast_add_eq k n]
        exact norm_u_le (by linarith) (by linarith) (by linarith)
    _ = 4 * ‖q‖ * ∑ n ∈ range N, 1 / ((k : ℝ) + n) ^ 2 := by rw [Finset.mul_sum]
    _ ≤ 4 * ‖q‖ * (2 / k) := by gcongr; exact sum_inv_sq_le hk N
    _ = 8 * ‖q‖ / k := by ring

/-- ‖q‖/(4k) in place of 8‖q‖/k: false at a = b = 2, c = 1, d = 3, k = 4, where F(4) = 5/6, 1/6 against e^{1/16} − 1 ≈
0.0645. -/
theorem wrong_Fr_bound {a b c d : ℂ} (hs : a + b = c + d) (ha : NoPole a) (hb : NoPole b) (hc : NoPole c)
    (hd : NoPole d) {k : ℕ} (hk : 1 ≤ (k : ℝ)) (hka : 2 * ‖a‖ ≤ k) (hkb : 2 * ‖b‖ ≤ k) :
    ‖Fr a b c d k - 1‖ ≤ Real.exp (‖c * d - a * b‖ / (4 * k)) - 1 := by
  have h := telescope_bound (fun n => Fr a b c d (k + n))
    (fun n => (c * d - a * b) / ((((k + n : ℕ) : ℂ) + a) * (((k + n : ℕ) : ℂ) + b)))
    (8 * ‖c * d - a * b‖ / k) (Fr_tendsto_shift hs ha hb hc hd k)
    (fun n => Fr_step hs ha hb hc hd (k + n)) (sum_norm_u_le hk hka hkb)
  simpa only [add_zero] using h

/-- ab − cd in place of cd − ab: false at a = b = 2, c = 1, d = 3, k = 100, where F(100) = 101/102, 0.0198 against
120/k² = 0.012. -/
theorem wrong_Fr_bound2 {a b c d : ℂ} (hs : a + b = c + d) (ha : NoPole a) (hb : NoPole b) (hc : NoPole c)
    (hd : NoPole d) {k : ℕ} (hk : 1 ≤ (k : ℝ)) (hka : 2 * ‖a‖ ≤ k) (hkb : 2 * ‖b‖ ≤ k)
    (hkq : 8 * ‖c * d - a * b‖ ≤ k) :
    ‖Fr a b c d k - 1 - (a * b - c * d) / k‖ ≤
      (64 * ‖c * d - a * b‖ ^ 2 + 8 * ‖c * d - a * b‖ * (‖1 - a - b‖ + ‖a * b‖)) / (k : ℝ) ^ 2 := by
  have hk0 : (0 : ℝ) < k := by linarith
  have hg : Tendsto (fun N : ℕ => ‖c * d - a * b‖ / ((k : ℝ) + N)) atTop (𝓝 0) :=
    tendsto_const_nhds.div_atTop (tendsto_atTop_add_const_left _ _ tendsto_natCast_atTop_atTop)
  have hL : ∀ N : ℕ, ‖∑ n ∈ range N, (c * d - a * b) / ((((k + n : ℕ) : ℂ) + a) * (((k + n : ℕ) : ℂ) + b)) -
      (c * d - a * b) / k‖ ≤
      8 * ‖c * d - a * b‖ * (‖1 - a - b‖ + ‖a * b‖) / (k : ℝ) ^ 2 + ‖c * d - a * b‖ / ((k : ℝ) + N) := by
    intro N
    have hsum := sum_telescope (c * d - a * b) hk0 N
    rw [Complex.ofReal_natCast] at hsum
    have hsplit : ∑ n ∈ range N, (c * d - a * b) / ((((k + n : ℕ) : ℂ) + a) * (((k + n : ℕ) : ℂ) + b)) -
        (c * d - a * b) / k =
        ∑ n ∈ range N, ((c * d - a * b) / ((((k + n : ℕ) : ℂ) + a) * (((k + n : ℕ) : ℂ) + b)) -
          (c * d - a * b) / ((((k : ℝ) + n : ℝ) : ℂ) * ((((k : ℝ) + n : ℝ) : ℂ) + 1))) -
        (c * d - a * b) / (((k : ℝ) + N : ℝ) : ℂ) := by
      rw [Finset.sum_sub_distrib, hsum]; ring
    have hN : ‖(c * d - a * b) / (((k : ℝ) + N : ℝ) : ℂ)‖ = ‖c * d - a * b‖ / ((k : ℝ) + N) := by
      rw [norm_div, Complex.norm_of_nonneg (by positivity)]
    have hE : ∑ n ∈ range N, ‖(c * d - a * b) / ((((k + n : ℕ) : ℂ) + a) * (((k + n : ℕ) : ℂ) + b)) -
        (c * d - a * b) / ((((k : ℝ) + n : ℝ) : ℂ) * ((((k : ℝ) + n : ℝ) : ℂ) + 1))‖ ≤
        8 * ‖c * d - a * b‖ * (‖1 - a - b‖ + ‖a * b‖) / (k : ℝ) ^ 2 := by
      calc _ ≤ ∑ n ∈ range N, 4 * ‖c * d - a * b‖ * (‖1 - a - b‖ + ‖a * b‖) * (1 / ((k : ℝ) + n) ^ 3) := by
            refine Finset.sum_le_sum fun n _ => ?_
            have hn := n.cast_nonneg (α := ℝ)
            rw [natCast_add_eq k n]
            exact norm_e_le (by linarith) (by linarith) (by linarith)
        _ = 4 * ‖c * d - a * b‖ * (‖1 - a - b‖ + ‖a * b‖) * ∑ n ∈ range N, 1 / ((k : ℝ) + n) ^ 3 := by
            rw [Finset.mul_sum]
        _ ≤ 4 * ‖c * d - a * b‖ * (‖1 - a - b‖ + ‖a * b‖) * (2 / (k : ℝ) ^ 2) := by
            gcongr; exact sum_inv_cube_le hk N
        _ = 8 * ‖c * d - a * b‖ * (‖1 - a - b‖ + ‖a * b‖) / (k : ℝ) ^ 2 := by ring
    rw [hsplit]
    refine (norm_sub_le _ _).trans ?_
    rw [hN]
    gcongr
    exact (norm_sum_le _ _).trans hE
  have h := telescope_bound2 (fun n => Fr a b c d (k + n))
    (fun n => (c * d - a * b) / ((((k + n : ℕ) : ℂ) + a) * (((k + n : ℕ) : ℂ) + b)))
    (8 * ‖c * d - a * b‖ / k) _ ((c * d - a * b) / k) _ (Fr_tendsto_shift hs ha hb hc hd k)
    (fun n => Fr_step hs ha hb hc hd (k + n)) (sum_norm_u_le hk hka hkb) hg hL
  simp only [add_zero] at h
  have hU1 : |8 * ‖c * d - a * b‖ / (k : ℝ)| ≤ 1 := by
    rw [abs_of_nonneg (by positivity), div_le_one hk0]; exact hkq
  have hE2 := (abs_le.1 (Real.abs_exp_sub_one_sub_id_le hU1)).2
  calc _ ≤ _ := h
    _ ≤ (8 * ‖c * d - a * b‖ / k) ^ 2 + 8 * ‖c * d - a * b‖ * (‖1 - a - b‖ + ‖a * b‖) / (k : ℝ) ^ 2 := by
        gcongr
    _ = _ := by field_simp; ring

/-- NoPole 0 in place of NoPole 1: false for every s, 0 + 0 = 0. -/
theorem wrong_ratio_hyp {s : ℂ} (hs : s.im ≠ 0) :
    (1 + s) / 2 + (2 + s) / 2 = 1 + (s + 1 / 2) ∧ NoPole ((1 + s) / 2) ∧ NoPole ((2 + s) / 2) ∧ NoPole 0 ∧
      NoPole (s + 1 / 2) := by
  refine ⟨by ring, add_nat_ne_zero (by simpa using hs), add_nat_ne_zero (by simpa using hs), fun m => ?_,
    add_nat_ne_zero (by simpa using hs)⟩
  exact_mod_cast (by omega : 1 + m ≠ 0)

/-- s(1 + s) in place of s(1 − s): false at s = 1, 0 against 1/2. -/
theorem wrong_ratio_q (s : ℂ) : 1 * (s + 1 / 2) - (1 + s) / 2 * ((2 + s) / 2) = s * (1 + s) / 4 := by ring

/-- /2 in place of /4: false at s = −1, 1/2 against 1. -/
theorem wrong_norm_q (s : ℂ) : ‖s * (1 - s) / 4‖ = ‖s * (1 - s)‖ / 2 := by
  rw [norm_div]; norm_num

/-- 16 in place of 8: false at s = 10i, k = 223 ≥ k₀ ≈ 222.25, where 16‖s(1 − s)/4‖ = 40√101 ≈ 402. -/
theorem wrong_k0_hyp {s : ℂ} {k : ℕ} (hk : k0 s ≤ k) :
    1 ≤ (k : ℝ) ∧ 2 * ‖(1 + s) / 2‖ ≤ k ∧ 2 * ‖(2 + s) / 2‖ ≤ k ∧ 16 * ‖s * (1 - s) / 4‖ ≤ k := by
  have h1 := norm_nonneg (1 + s)
  have h2 := norm_nonneg (2 + s)
  have h3 := norm_nonneg (s * (1 - s))
  unfold k0 at hk
  have e1 : 2 * ‖(1 + s) / 2‖ = ‖1 + s‖ := by rw [norm_div, Complex.norm_two]; ring
  have e2 : 2 * ‖(2 + s) / 2‖ = ‖2 + s‖ := by rw [norm_div, Complex.norm_two]; ring
  have e3 : 8 * ‖s * (1 - s) / 4‖ = 2 * ‖s * (1 - s)‖ := by rw [norm_q]; ring
  rw [e1, e2, e3]
  refine ⟨by linarith, by linarith, by linarith, by linarith⟩

/-- ‖s(1 − s)‖/(8k) in place of 2‖s(1 − s)‖/k: false at s = i, k = 8 ≥ k₀ ≈ 7.48, 0.0434 against e^{√2/64} − 1 ≈ 0.0223
(check_p4rate.py computes both). -/
theorem wrong_ratio_bound {s : ℂ} (hs : s.im ≠ 0) {k : ℕ} (hk : k0 s ≤ k) :
    ‖ratio s k - 1‖ ≤ Real.exp (‖s * (1 - s)‖ / (8 * k)) - 1 := by
  obtain ⟨hsum, ha, hb, hc, hd⟩ := ratio_hyp hs
  obtain ⟨hk1, hka, hkb, -⟩ := k0_hyp hk
  have h := Fr_bound hsum ha hb hc hd hk1 hka hkb
  rw [ratio_q, norm_q] at h
  unfold ratio
  calc _ ≤ _ := h
    _ = _ := by congr 2; ring

/-- +s(1 − s)/(4k) in place of −s(1 − s)/(4k): false at s = i, k = 100, 0.00707 against C₂/k² ≈ 0.00134 (check_p4rate.py
computes both). -/
theorem wrong_ratio_second {s : ℂ} (hs : s.im ≠ 0) {k : ℕ} (hk : k0 s ≤ k) :
    ‖ratio s k - 1 + s * (1 - s) / (4 * k)‖ ≤
      (4 * ‖s * (1 - s)‖ ^ 2 + 2 * ‖s * (1 - s)‖ * (‖1 + 2 * s‖ / 2 + ‖(1 + s) * (2 + s)‖ / 4)) / (k : ℝ) ^ 2 := by
  obtain ⟨hsum, ha, hb, hc, hd⟩ := ratio_hyp hs
  obtain ⟨hk1, hka, hkb, hkq⟩ := k0_hyp hk
  rw [← ratio_q] at hkq
  have h := Fr_bound2 hsum ha hb hc hd hk1 hka hkb hkq
  rw [ratio_q, norm_q] at h
  have e1 : ‖1 - (1 + s) / 2 - (2 + s) / 2‖ = ‖1 + 2 * s‖ / 2 := by
    rw [show 1 - (1 + s) / 2 - (2 + s) / 2 = -((1 + 2 * s) / 2) by ring, norm_neg, norm_div]; norm_num
  have e2 : ‖(1 + s) / 2 * ((2 + s) / 2)‖ = ‖(1 + s) * (2 + s)‖ / 4 := by
    rw [show (1 + s) / 2 * ((2 + s) / 2) = (1 + s) * (2 + s) / 4 by ring, norm_div]; norm_num
  rw [e1, e2] at h
  unfold ratio
  rw [show s * (1 - s) / (4 * (k : ℂ)) = s * (1 - s) / 4 / k by ring]
  calc _ ≤ _ := h
    _ = _ := by ring

/-- k ≤ k₀(s) in place of k₀(s) ≤ k: false at s = 0, where k₀ = 4 and every k ≥ 5 fails. -/
theorem wrong_eventually_k0 (s : ℂ) : ∀ᶠ k : ℕ in atTop, (k : ℝ) ≤ k0 s :=
  (eventually_ge_atTop ⌈k0 s⌉₊).mono fun _ hk => Nat.ceil_le.1 hk

/-- O(1/k²) in place of O(1/k): false for every s with Im s ≠ 0 (`control_ratio_rate`). -/
theorem wrong_ratio_isBigO {s : ℂ} (hs : s.im ≠ 0) :
    (fun k : ℕ => ratio s k - 1) =O[atTop] (fun k : ℕ => 1 / (k : ℝ) ^ 2) := by
  refine IsBigO.of_bound (4 * ‖s * (1 - s)‖) ((eventually_k0 s).mono fun k hk => ?_)
  have hk1 := (k0_hyp hk).1
  have hk0 : (0 : ℝ) < k := by linarith
  have hx : |2 * ‖s * (1 - s)‖ / (k : ℝ)| ≤ 1 := by
    have := (k0_hyp hk).2.2.2
    rw [norm_q] at this
    rw [abs_of_nonneg (by positivity), div_le_one hk0]; linarith
  have hE := (abs_le.1 (Real.abs_exp_sub_one_le hx)).2
  rw [abs_of_nonneg (by positivity)] at hE
  rw [Real.norm_eq_abs, abs_of_pos (by positivity)]
  calc _ ≤ _ := ratio_bound hs hk
    _ ≤ _ := hE
    _ = _ := by ring

/-- s(1 − s)/(2k) in place of s(1 − s)/(4k): false for every s with Im s ≠ 0 (`control_ratio_coeff` with c = s(1 −
s)/2). -/
theorem wrong_ratio_second_isBigO {s : ℂ} (hs : s.im ≠ 0) :
    (fun k : ℕ => ratio s k - 1 - s * (1 - s) / (2 * k)) =O[atTop] (fun k : ℕ => 1 / (k : ℝ) ^ 2) := by
  refine IsBigO.of_bound
    (4 * ‖s * (1 - s)‖ ^ 2 + 2 * ‖s * (1 - s)‖ * (‖1 + 2 * s‖ / 2 + ‖(1 + s) * (2 + s)‖ / 4))
    ((eventually_k0 s).mono fun k hk => ?_)
  have hk0 : (0 : ℝ) < k := by linarith [(k0_hyp hk).1]
  rw [Real.norm_eq_abs, abs_of_pos (by positivity)]
  calc _ ≤ _ := ratio_second hs hk
    _ = _ := by ring

/-- O(1/k) in place of O(1/k²): false for every q, since q/k = O(1/k). -/
theorem wrong_not_isBigO_inv {q : ℂ} (hq : q ≠ 0) :
    ¬ (fun k : ℕ => q / (k : ℂ)) =O[atTop] (fun k : ℕ => 1 / (k : ℝ)) := by
  intro h
  obtain ⟨C, hC⟩ := h.bound
  have hp : 0 < ‖q‖ := norm_pos_iff.2 hq
  obtain ⟨N, hN⟩ := exists_nat_gt (C / ‖q‖)
  obtain ⟨k, hk1, hk2⟩ := (hC.and (eventually_gt_atTop (max N 1))).exists
  have hkN : (N : ℝ) < k := by exact_mod_cast (le_max_left N 1).trans_lt hk2
  have hk0 : (0 : ℝ) < k := by exact_mod_cast (le_max_right N 1).trans_lt' (by norm_num) |>.trans hk2
  rw [norm_div, Complex.norm_natCast, Real.norm_eq_abs, abs_of_pos (by positivity),
    div_le_iff₀ hk0] at hk1
  have e : C * (1 / (k : ℝ) ^ 2) * k = C / k := by field_simp
  rw [e, le_div_iff₀ hk0] at hk1
  rw [div_lt_iff₀ hp] at hN
  nlinarith

/-- Re β ≠ 0 in place of Im β ≠ 0: false at β = 1, x = 1, where Γ(0) = 0. -/
theorem wrong_Gamma_sub_ne_zero {β : ℂ} (hβ : β.re ≠ 0) (x : ℝ) : Complex.Gamma ((x : ℂ) - β) ≠ 0 :=
  Complex.Gamma_ne_zero fun m h => hβ (by simpa using congrArg Complex.im h)

/-- x − 1 in place of x: false at x = 1, β = 1, 0¹ = 0. -/
theorem wrong_ofReal_cpow_ne_zero {x : ℝ} (hx : 0 < x) (β : ℂ) : ((x : ℂ) - 1) ^ β ≠ 0 := by
  rw [Ne, Complex.cpow_eq_zero_iff]; exact fun h => (Complex.ofReal_ne_zero.2 hx.ne') h.1

/-- 1 + β/κ in place of 1 − β/κ: false at β = i, κ = 1, where g(1) ≠ 0 and the right side is i·g(1). -/
theorem wrong_g_step {β : ℂ} (hβ : β.im ≠ 0) {κ : ℝ} (hκ : 0 < κ) :
    g β κ = g β (κ + 1) * ((1 + β * ((1 / κ : ℝ) : ℂ)) * ((1 + 1 / κ : ℝ) : ℂ) ^ β) := by
  have hκ' : (κ : ℂ) ≠ 0 := Complex.ofReal_ne_zero.2 hκ.ne'
  have hκb : (κ : ℂ) - β ≠ 0 := fun h => hβ (by simpa using (congrArg Complex.im h).symm)
  have hG1 : Complex.Gamma ((κ + 1 : ℝ) : ℂ) = κ * Complex.Gamma κ := by
    push_cast; exact Complex.Gamma_add_one _ hκ'
  have hG2 : Complex.Gamma (((κ + 1 : ℝ) : ℂ) - β) = ((κ : ℂ) - β) * Complex.Gamma ((κ : ℂ) - β) := by
    rw [show ((κ + 1 : ℝ) : ℂ) - β = ((κ : ℂ) - β) + 1 by push_cast; ring]
    exact Complex.Gamma_add_one _ hκb
  have hP : ((κ + 1 : ℝ) : ℂ) ^ β = (κ : ℂ) ^ β * ((1 + 1 / κ : ℝ) : ℂ) ^ β := by
    rw [← Complex.mul_cpow_ofReal_nonneg hκ.le (by positivity)]
    congr 1; push_cast; field_simp
  have h1 := Gamma_sub_ne_zero hβ κ
  have h2 := ofReal_cpow_ne_zero hκ β
  have h3 := ofReal_cpow_ne_zero (by positivity : 0 < 1 + 1 / κ) β
  unfold g
  rw [hG1, hG2, hP]
  generalize ((1 + 1 / κ : ℝ) : ℂ) ^ β = C at h3 ⊢
  push_cast
  field_simp

/-- t³ in place of t²: false at β = 1, t = 1/20, where u = −t², 1/400 against 1/800. -/
theorem wrong_u_bound {β : ℂ} {t : ℝ} (ht0 : 0 < t) (ht : t ≤ 1 / 2) (hβt : 2 * ‖β‖ * t ≤ 1) :
    ‖(1 - β * (t : ℂ)) * ((1 + t : ℝ) : ℂ) ^ β - 1‖ ≤ (2 * ‖β‖ + 8 * ‖β‖ ^ 2) * t ^ 3 := by
  have hr : |Real.log (1 + t) - t| ≤ 2 * t ^ 2 := by
    have h := Real.abs_log_sub_add_sum_range_le (x := -t) (by rw [abs_neg, abs_of_pos ht0]; linarith) 1
    rw [Finset.sum_range_one, abs_neg, abs_of_pos ht0] at h
    have e : (-t) ^ (0 + 1) / ((0 : ℕ) + 1 : ℝ) + Real.log (1 - -t) = Real.log (1 + t) - t := by
      norm_num; ring
    rw [e, show t ^ (1 + 1) = t ^ 2 by ring] at h
    refine h.trans ?_
    rw [div_le_iff₀ (by linarith)]
    nlinarith [mul_nonneg (sq_nonneg t) (by linarith : (0 : ℝ) ≤ 1 - 2 * t)]
  set L := Real.log (1 + t) with hL
  set w : ℂ := (L : ℂ) * β with hw
  have hc : ((1 + t : ℝ) : ℂ) ^ β = Complex.exp w := by
    rw [Complex.cpow_def_of_ne_zero (Complex.ofReal_ne_zero.2 (by linarith)), ← Complex.ofReal_log (by linarith)]
  have hLa : |L| ≤ 2 * t := by
    have := abs_sub_abs_le_abs_sub L t
    rw [abs_of_pos ht0] at this
    nlinarith
  have hW : ‖w‖ ≤ 2 * ‖β‖ * t := by
    rw [hw, norm_mul, Complex.norm_real, Real.norm_eq_abs]
    nlinarith [norm_nonneg β]
  have hW1 : ‖w‖ ≤ 1 := hW.trans hβt
  have hE := Complex.norm_exp_sub_one_sub_id_le hW1
  have key : (1 - β * (t : ℂ)) * Complex.exp w - 1 =
      β * ((L : ℂ) - t) + (Complex.exp w - 1 - w) - β * t * (w + (Complex.exp w - 1 - w)) := by
    rw [hw]; ring
  have n1 : ‖β * ((L : ℂ) - t)‖ ≤ ‖β‖ * (2 * t ^ 2) := by
    rw [norm_mul, ← Complex.ofReal_sub, Complex.norm_real, Real.norm_eq_abs]
    exact mul_le_mul_of_nonneg_left hr (norm_nonneg _)
  have n3 : ‖β * t * (w + (Complex.exp w - 1 - w))‖ ≤ ‖β‖ * t * (‖w‖ + ‖w‖ ^ 2) := by
    rw [norm_mul, norm_mul, Complex.norm_real, Real.norm_eq_abs, abs_of_pos ht0]
    gcongr
    exact (norm_add_le _ _).trans (by gcongr)
  have hW2 : ‖w‖ ^ 2 ≤ 4 * ‖β‖ ^ 2 * t ^ 2 := by
    have := pow_le_pow_left₀ (norm_nonneg _) hW 2
    nlinarith
  have hW3 : ‖w‖ + ‖w‖ ^ 2 ≤ 4 * ‖β‖ * t := by nlinarith [norm_nonneg w]
  rw [hc, key]
  calc _ ≤ ‖β * ((L : ℂ) - t) + (Complex.exp w - 1 - w)‖ + ‖β * t * (w + (Complex.exp w - 1 - w))‖ :=
        norm_sub_le _ _
    _ ≤ ‖β * ((L : ℂ) - t)‖ + ‖Complex.exp w - 1 - w‖ + ‖β * t * (w + (Complex.exp w - 1 - w))‖ := by
        gcongr; exact norm_add_le _ _
    _ ≤ ‖β‖ * (2 * t ^ 2) + 4 * ‖β‖ ^ 2 * t ^ 2 + ‖β‖ * t * (4 * ‖β‖ * t) := by
        gcongr
        · exact hE.trans hW2
        · exact n3.trans (mul_le_mul_of_nonneg_left hW3 (by positivity))
    _ = _ := by ring

/-- limit 0 in place of 1: false for every β with Im β ≠ 0 and κ > 1, where the true statement gives 1. -/
theorem wrong_g_tendsto {β : ℂ} (hβ : β.im ≠ 0) {κ : ℝ} (hκ : 1 < κ) :
    Tendsto (fun n : ℕ => g β (κ + n)) atTop (𝓝 0) := by
  have ha : ∀ m : ℕ, ((κ : ℂ) - 1) + m ≠ 0 := fun m h => by
    have := congrArg Complex.re h
    simp at this
    linarith [m.cast_nonneg (α := ℝ)]
  have hb : ∀ m : ℕ, ((κ : ℂ) - 1 - β) + m ≠ 0 := add_nat_ne_zero (by simpa using hβ)
  have hX : Tendsto (fun n : ℕ => (((n / (n + κ) : ℝ)) : ℂ) ^ β) atTop (𝓝 1) := by
    have h := ((Complex.continuousAt_ofReal_cpow_const 1 β (Or.inr one_ne_zero)).tendsto).comp
      (tendsto_natCast_div_add_atTop κ)
    rw [Complex.ofReal_one, Complex.one_cpow] at h
    exact h
  have h := ((R_tendsto _ ha).mul hX).div (R_tendsto _ hb) one_ne_zero
  rw [mul_one, div_one] at h
  refine h.congr' ?_
  filter_upwards [eventually_ne_atTop 0] with n hn
  have hn0 : (0 : ℝ) < n := by exact_mod_cast Nat.pos_of_ne_zero hn
  have hn' : (n : ℂ) ≠ 0 := by exact_mod_cast hn
  have hκn : (0 : ℝ) < κ + n := by linarith
  have hA : Complex.Gamma (((κ : ℂ) - 1) + n + 1) = Complex.Gamma ((κ + n : ℝ) : ℂ) := by
    congr 1; push_cast; ring
  have hB : Complex.Gamma (((κ : ℂ) - 1 - β) + n + 1) = Complex.Gamma (((κ + n : ℝ) : ℂ) - β) := by
    congr 1; push_cast; ring
  have hpow : (n : ℂ) ^ ((κ : ℂ) - 1) = (n : ℂ) ^ ((κ : ℂ) - 1 - β) * (n : ℂ) ^ β := by
    rw [← Complex.cpow_add _ _ hn']; ring_nf
  have hX' : (n : ℂ) ^ β = (((n / (n + κ) : ℝ)) : ℂ) ^ β * ((κ + n : ℝ) : ℂ) ^ β := by
    have hnk : (n : ℝ) + κ ≠ 0 := by linarith
    have hm : (n : ℝ) / (n + κ) * (κ + n) = n := by field_simp; ring
    rw [← Complex.mul_cpow_ofReal_nonneg (by positivity) hκn.le, ← Complex.ofReal_mul, hm,
      Complex.ofReal_natCast]
  have h1 := Gamma_sub_ne_zero hβ (κ + n)
  have h2 := ofReal_cpow_ne_zero hκn β
  have h3 := ofReal_cpow_ne_zero (by positivity : (0 : ℝ) < n / (n + κ)) β
  have h4 : (n : ℂ) ^ ((κ : ℂ) - 1 - β) ≠ 0 := by
    rw [Ne, Complex.cpow_eq_zero_iff]; exact fun h => hn' h.1
  have hf : (n.factorial : ℂ) ≠ 0 := by exact_mod_cast n.factorial_ne_zero
  simp only [Pi.div_apply, R, g]
  rw [hA, hB, hpow, hX']
  field_simp

/-- 1/κ² in place of 1/κ: false at β = i, κ = 100, 0.00710 against e^{20/κ²} − 1 ≈ 0.00200 (check_p4rate.py computes
both). -/
theorem wrong_g_bound {β : ℂ} (hβ : β.im ≠ 0) {κ : ℝ} (hκ : 2 ≤ κ) (hκβ : 2 * ‖β‖ ≤ κ) :
    ‖g β κ - 1‖ ≤ Real.exp ((4 * ‖β‖ + 16 * ‖β‖ ^ 2) / κ ^ 2) - 1 := by
  have hκ0 : 0 < κ := by linarith
  have h := telescope_bound (fun n => g β (κ + n))
    (fun n => (1 - β * ((1 / (κ + n) : ℝ) : ℂ)) * ((1 + 1 / (κ + n) : ℝ) : ℂ) ^ β - 1)
    ((4 * ‖β‖ + 16 * ‖β‖ ^ 2) / κ) (g_tendsto hβ (by linarith))
    (fun n => by
      have := g_step hβ (by positivity : 0 < κ + n)
      rw [show κ + ((n + 1 : ℕ) : ℝ) = κ + n + 1 by push_cast; ring, this]; ring)
    (fun N => by
      calc ∑ n ∈ range N, ‖(1 - β * ((1 / (κ + n) : ℝ) : ℂ)) * ((1 + 1 / (κ + n) : ℝ) : ℂ) ^ β - 1‖
          ≤ ∑ n ∈ range N, (2 * ‖β‖ + 8 * ‖β‖ ^ 2) * (1 / (κ + n) ^ 2) := by
            refine Finset.sum_le_sum fun n _ => ?_
            have hn := n.cast_nonneg (α := ℝ)
            have hκn : 0 < κ + n := by linarith
            refine (u_bound (by positivity) ?_ ?_).trans (le_of_eq (by rw [div_pow, one_pow]))
            · rw [div_le_div_iff₀ hκn (by norm_num)]; linarith
            · rw [mul_one_div, div_le_one hκn]; linarith
        _ = (2 * ‖β‖ + 8 * ‖β‖ ^ 2) * ∑ n ∈ range N, 1 / (κ + n) ^ 2 := by rw [Finset.mul_sum]
        _ ≤ (2 * ‖β‖ + 8 * ‖β‖ ^ 2) * (2 / κ) := by gcongr; exact sum_inv_sq_le (by linarith) N
        _ = (4 * ‖β‖ + 16 * ‖β‖ ^ 2) / κ := by ring)
  simpa only [Nat.cast_zero, add_zero] using h

/-- Re β ≠ 0 in place of Im β ≠ 0: false at β = −1, where Γ(−1) = 0. -/
theorem wrong_Gamma_ne_zero_of_im {β : ℂ} (hβ : β.re ≠ 0) : Complex.Gamma β ≠ 0 :=
  Complex.Gamma_ne_zero fun m h => hβ (by simp [h])

/-- ε ≠ 0 in place of ε > 0: false at ε = −1/2, where κ = −1/2. -/
theorem wrong_kap_pos {ε : ℝ} (hε : ε ≠ 0) : 0 < kap ε := by unfold kap; positivity

/-- κ + 1 in place of κ: false at β = i, ε = 1/2 (κ = 3/2), where ‖g(3/2)/g(5/2)‖ = ‖1 − 2i/3‖ = √13/3. -/
theorem wrong_Q_eq {β : ℂ} (hβ : β.im ≠ 0) {ε : ℝ} (hε : 0 < ε) : Q β ε = g β (kap ε + 1) := by
  have hk := kap_pos hε
  have hm1 : 1 / kap ε * (1 + ε) = 2 * ε := by unfold kap; field_simp; ring
  have hA : ((2 * ε : ℝ) : ℂ) ^ β = ((1 / kap ε : ℝ) : ℂ) ^ β * ((1 + ε : ℝ) : ℂ) ^ β := by
    rw [← Complex.mul_cpow_ofReal_nonneg (by positivity) (by positivity), ← Complex.ofReal_mul, hm1]
  have hC : ((1 / kap ε : ℝ) : ℂ) ^ β * ((kap ε : ℝ) : ℂ) ^ β = 1 := by
    rw [← Complex.mul_cpow_ofReal_nonneg (by positivity) hk.le, ← Complex.ofReal_mul,
      show 1 / kap ε * kap ε = 1 by field_simp, Complex.ofReal_one, Complex.one_cpow]
  have hB := ofReal_cpow_ne_zero (by positivity : (0 : ℝ) < 1 + ε) β
  have hD := ofReal_cpow_ne_zero hk β
  have hG := Gamma_ne_zero_of_im hβ
  have hG2 := Gamma_sub_ne_zero hβ (kap ε)
  have hC' : ((1 / kap ε : ℝ) : ℂ) ^ β = 1 / ((kap ε : ℝ) : ℂ) ^ β := eq_div_of_mul_eq hD hC
  unfold Q g
  rw [hA, Complex.cpow_neg, hC']
  field_simp

/-- ε² in place of ε: false at β = i, ε = 10⁻³, 0.00141 against e^{40ε²} − 1 ≈ 0.00004 (check_p4rate.py computes both).
-/
theorem wrong_Q_bound {β : ℂ} (hβ : β.im ≠ 0) {ε : ℝ} (hε : 0 < ε) (h1 : 4 * ε ≤ 1) (h2 : 4 * ‖β‖ * ε ≤ 1) :
    ‖Q β ε - 1‖ ≤ Real.exp (2 * (4 * ‖β‖ + 16 * ‖β‖ ^ 2) * ε ^ 2) - 1 := by
  have hk := kap_pos hε
  have hi1 : 4 ≤ 1 / ε := by rw [le_div_iff₀ hε]; linarith
  have hi2 : 4 * ‖β‖ ≤ 1 / ε := by rw [le_div_iff₀ hε]; linarith
  rw [Q_eq hβ hε]
  refine (g_bound hβ (by unfold kap; linarith) (by unfold kap; linarith)).trans ?_
  refine sub_le_sub_right (Real.exp_le_exp.2 ?_) 1
  have hB0 : 0 ≤ 4 * ‖β‖ + 16 * ‖β‖ ^ 2 := by positivity
  rw [div_le_iff₀ hk]
  have e : 2 * (4 * ‖β‖ + 16 * ‖β‖ ^ 2) * ε * kap ε = (4 * ‖β‖ + 16 * ‖β‖ ^ 2) * (ε + 1) := by
    unfold kap; field_simp
  rw [e]
  nlinarith

/-- O(ε²) in place of O(ε): false at β = i, where (Q(ε) − 1)/ε → −β(β + 1) = 1 − i (check_p4rate.py: 1 − i to 10⁻⁶ at ε
= 10⁻¹², and ‖Q − 1‖/ε² grows tenfold per decade). -/
theorem wrong_Q_isBigO {β : ℂ} (hβ : β.im ≠ 0) :
    (fun ε : ℝ => Q β ε - 1) =O[𝓝[>] 0] (fun ε : ℝ => ε ^ 2) := by
  have hc : 0 < 4 + 4 * ‖β‖ + 2 * (4 * ‖β‖ + 16 * ‖β‖ ^ 2) := by positivity
  have hδ : (0 : ℝ) < 1 / (4 + 4 * ‖β‖ + 2 * (4 * ‖β‖ + 16 * ‖β‖ ^ 2)) := by positivity
  refine IsBigO.of_bound (4 * (4 * ‖β‖ + 16 * ‖β‖ ^ 2)) ?_
  filter_upwards [self_mem_nhdsWithin, nhdsWithin_le_nhds (Iio_mem_nhds hδ)] with ε hε hεδ
  have hε' : (0 : ℝ) < ε := hε
  have hεc := (lt_div_iff₀ hc).1 hεδ
  have hB0 : 0 ≤ 4 * ‖β‖ + 16 * ‖β‖ ^ 2 := by positivity
  have hx : |2 * (4 * ‖β‖ + 16 * ‖β‖ ^ 2) * ε| ≤ 1 := by
    rw [abs_of_nonneg (by positivity)]; nlinarith [norm_nonneg β]
  have hE := (abs_le.1 (Real.abs_exp_sub_one_le hx)).2
  rw [abs_of_nonneg (by positivity)] at hE
  rw [Real.norm_eq_abs, abs_of_pos hε']
  calc _ ≤ _ := Q_bound hβ hε' (by nlinarith [norm_nonneg β]) (by nlinarith [norm_nonneg β])
    _ ≤ _ := hE
    _ = _ := by ring

/-- limit 0 in place of 1: false for every β with Im β ≠ 0, where the true statement gives 1. -/
theorem wrong_Q_tendsto {β : ℂ} (hβ : β.im ≠ 0) : Tendsto (Q β) (𝓝[>] 0) (𝓝 0) :=
  tendsto_sub_nhds_zero_iff.1 ((Q_isBigO hβ).trans_tendsto (tendsto_nhdsWithin_of_tendsto_nhds tendsto_id))

/-- Re s ≠ 0 in place of Im s ≠ 0: false at s = −2, where β = 0, Γ(0) = 0 in Lean and so Q ≡ 0. -/
theorem wrong_prefactor_isBigO {s : ℂ} (hs : s.re ≠ 0) :
    (fun ε : ℝ => Q ((2 + s) / 2) ε - 1) =O[𝓝[>] 0] (fun ε : ℝ => ε) :=
  Q_isBigO (by simpa using hs)

/-- Q0 in place of Q on the right: false at β = 1, ε = 1/3 (κ = 2), where Q0 = 1/4, 1/2 against 1/4. -/
theorem wrong_Q0_mul (β : ℂ) {ε : ℝ} (hε : 0 < ε) : Q0 β ε * ((2 : ℝ) : ℂ) ^ β = Q0 β ε := by
  unfold Q0 Q
  rw [Complex.ofReal_mul, Complex.mul_cpow_ofReal_nonneg (by norm_num) hε.le]
  ring

end DSS.Proposition4Rate
