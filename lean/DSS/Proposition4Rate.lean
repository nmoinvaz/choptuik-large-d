import DSS.Proposition4

/-!
# Proposition 4 of the math paper, the rates of steps (vi) and (iv) (#1135, FORMAL.md row 8)

`DSS/Proposition4.lean` proves the limit 1 of step (vi)'s Gamma ratio (`gamma_ratio`). Here s ∈ ℂ with Im s ≠ 0 (the
paper's s = iμω), α = (1 + s)/2, β = (2 + s)/2 and κ = (1 + 1/ε)/2. This file proves, with explicit constants:

1. telescoping: if f(n) = f(n + 1)(1 + u_n) and f(n) → 1, then ‖f(0) − 1‖ ≤ exp(Σ‖u_n‖) − 1; to second order,
   ‖f(0) − 1 − L‖ ≤ exp(U) − 1 − U + δ when every partial sum Σ_{n<N} u_n is within δ + g(N) of L and g → 0
   (`telescope_bound`, `telescope_bound2`);
2. for a + b = c + d and no poles, F(k) = Γ(a + k)Γ(b + k)/(Γ(c + k)Γ(d + k)) has ‖F(k) − 1‖ ≤ exp(8‖cd − ab‖/k) − 1
   and ‖F(k) − 1 − (cd − ab)/k‖ ≤ (64‖cd − ab‖² + 8‖cd − ab‖(‖1 − a − b‖ + ‖ab‖))/k² for k ≥ 1, 2‖a‖, 2‖b‖,
   8‖cd − ab‖ (`Fr_bound`, `Fr_bound2`);
3. step (vi): Γ(k + α)Γ(k + β)/(Γ(k + 1)Γ(k + s + ½)) = 1 + O(1/k), and its 1/k term is s(1 − s)/(4k), with a
   remainder at most C₂(s)/k² for k ≥ k₀(s) (`ratio_bound`, `ratio_second`, `ratio_isBigO`, `ratio_second_isBigO`);
4. step (iv) at leading order: P(κ)(2ε)^β(1 + ε)^{−β}Γ(β) = Γ(κ)/(Γ(κ − β)κ^β) (`Q_eq`), and
   ‖Γ(κ)/(Γ(κ − β)κ^β) − 1‖ ≤ exp((4‖β‖ + 16‖β‖²)/κ) − 1 for real κ ≥ 2, 2‖β‖ (`g_bound`), so the prefactor is
   1 + O(ε) as ε → 0⁺ for every β with Im β ≠ 0 (`Q_bound`, `Q_isBigO`, `Q_tendsto`; β = (2 + s)/2:
   `prefactor_isBigO`);
5. controls, false statements proved false: no 1/k coefficient other than s(1 − s)/4 leaves a remainder O(1/k²)
   (`control_ratio_coeff`), so the ratio is not 1 + O(1/k²) (`control_ratio_rate`); without the factor 2 of (2ε)^β the
   prefactor tends to 2^{−β}, not 1, when Re β ≠ 0 (`control_no_two`).

Not proved here: step (v). Binet's series of step (iv) to every order, with Gevrey bounds for every radius below π, is
in `DSS/Proposition4Binet.lean`; steps (i), (ii) and (iii) are in `DSS/Proposition4Euler.lean`,
`DSS/Proposition4Watson.lean` and `DSS/DarbouxH.lean`.
-/

open Complex Filter Topology Finset Asymptotics

noncomputable section

namespace DSS.Proposition4Rate

open DSS.Proposition4 (R R_tendsto add_nat_ne_zero)

/-! ## 1. Products, telescoping and sums -/

/-- ‖∏(1 + u_i) − 1 − Σu_i‖ ≤ exp(Σ‖u_i‖) − 1 − Σ‖u_i‖; the first order is Mathlib's
`Finset.norm_prod_one_add_sub_one_le`. -/
lemma norm_prod_one_add_sub_one_sub_sum_le {ι : Type*} (S : Finset ι) (u : ι → ℂ) :
    ‖∏ i ∈ S, (1 + u i) - 1 - ∑ i ∈ S, u i‖ ≤ Real.exp (∑ i ∈ S, ‖u i‖) - 1 - ∑ i ∈ S, ‖u i‖ := by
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

/-- e^σ − 1 − σ increases on σ ≥ 0. -/
lemma exp_sub_one_sub_mono {σ U : ℝ} (hσ : 0 ≤ σ) (h : σ ≤ U) :
    Real.exp σ - 1 - σ ≤ Real.exp U - 1 - U := by
  have h1 : Real.exp U = Real.exp σ * Real.exp (U - σ) := by rw [← Real.exp_add]; congr 1; ring
  have h2 := Real.add_one_le_exp (U - σ)
  have h3 : 1 ≤ Real.exp σ := Real.one_le_exp hσ
  nlinarith [mul_le_mul_of_nonneg_left h2 (Real.exp_pos σ).le,
    mul_nonneg (sub_nonneg.2 h3) (sub_nonneg.2 h)]

/-- f(0) = f(N)∏_{n<N}(1 + u_n) when f(n) = f(n + 1)(1 + u_n). -/
lemma telescope_eq (f u : ℕ → ℂ) (h : ∀ n, f n = f (n + 1) * (1 + u n)) (N : ℕ) :
    f 0 = f N * ∏ n ∈ range N, (1 + u n) := by
  induction N with
  | zero => simp
  | succ N ih => rw [ih, Finset.prod_range_succ, h N]; ring

/-- If f → 1, f(n) = f(n + 1)(1 + u_n) and Σ_{n<N}‖u_n‖ ≤ U for every N, then ‖f(0) − 1‖ ≤ e^U − 1. -/
lemma telescope_bound (f u : ℕ → ℂ) (U : ℝ) (hf : Tendsto f atTop (𝓝 1))
    (h : ∀ n, f n = f (n + 1) * (1 + u n)) (hU : ∀ N, ∑ n ∈ range N, ‖u n‖ ≤ U) :
    ‖f 0 - 1‖ ≤ Real.exp U - 1 := by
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

/-- The second order: if moreover ‖Σ_{n<N}u_n − L‖ ≤ δ + g(N) with g → 0, then
‖f(0) − 1 − L‖ ≤ e^U − 1 − U + δ. -/
lemma telescope_bound2 (f u : ℕ → ℂ) (U δ : ℝ) (L : ℂ) (g : ℕ → ℝ) (hf : Tendsto f atTop (𝓝 1))
    (h : ∀ n, f n = f (n + 1) * (1 + u n)) (hU : ∀ N, ∑ n ∈ range N, ‖u n‖ ≤ U)
    (hg : Tendsto g atTop (𝓝 0)) (hL : ∀ N, ‖∑ n ∈ range N, u n - L‖ ≤ δ + g N) :
    ‖f 0 - 1 - L‖ ≤ Real.exp U - 1 - U + δ := by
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

/-- 1/x² ≤ 2/x − 2/(x + 1) for x ≥ 1. -/
lemma inv_sq_le_telescope {x : ℝ} (hx : 1 ≤ x) : 1 / x ^ 2 ≤ 2 / x - 2 / (x + 1) := by
  have hx0 : 0 < x := by linarith
  have e : 2 / x - 2 / (x + 1) - 1 / x ^ 2 = (x - 1) / (x ^ 2 * (x + 1)) := by
    field_simp; ring
  have : 0 ≤ (x - 1) / (x ^ 2 * (x + 1)) := div_nonneg (by linarith) (by positivity)
  linarith

/-- Σ_{n<N} 1/(κ + n)² ≤ 2/κ for κ ≥ 1. -/
lemma sum_inv_sq_le {κ : ℝ} (hκ : 1 ≤ κ) (N : ℕ) : ∑ n ∈ range N, 1 / (κ + n) ^ 2 ≤ 2 / κ := by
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

/-- Σ_{n<N} 1/(κ + n)³ ≤ 2/κ² for κ ≥ 1. -/
lemma sum_inv_cube_le {κ : ℝ} (hκ : 1 ≤ κ) (N : ℕ) : ∑ n ∈ range N, 1 / (κ + n) ^ 3 ≤ 2 / κ ^ 2 := by
  have hκ0 : 0 < κ := by linarith
  calc ∑ n ∈ range N, 1 / (κ + n) ^ 3 ≤ ∑ n ∈ range N, 1 / κ * (1 / (κ + n) ^ 2) := by
        refine Finset.sum_le_sum fun n _ => ?_
        have hn : κ ≤ κ + n := by have := n.cast_nonneg (α := ℝ); linarith
        rw [(fun y : ℝ => show 1 / y ^ 3 = 1 / y * (1 / y ^ 2) by ring) (κ + n)]
        exact mul_le_mul_of_nonneg_right (one_div_le_one_div_of_le hκ0 hn) (by positivity)
    _ = 1 / κ * ∑ n ∈ range N, 1 / (κ + n) ^ 2 := by rw [Finset.mul_sum]
    _ ≤ 1 / κ * (2 / κ) := by gcongr; exact sum_inv_sq_le hκ N
    _ = 2 / κ ^ 2 := by ring

/-- Σ_{n<N} q/((κ + n)(κ + n + 1)) = q/κ − q/(κ + N). -/
lemma sum_telescope (q : ℂ) {κ : ℝ} (hκ : 0 < κ) (N : ℕ) :
    ∑ n ∈ range N, q / (((κ + n : ℝ) : ℂ) * (((κ + n : ℝ) : ℂ) + 1)) = q / κ - q / ((κ + N : ℝ) : ℂ) := by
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

/-- ‖(x + a)(x + b)‖ ≥ x²/4 when 2‖a‖, 2‖b‖ ≤ x. -/
lemma norm_mul_add_ge {a b : ℂ} {x : ℝ} (ha : 2 * ‖a‖ ≤ x) (hb : 2 * ‖b‖ ≤ x) :
    x ^ 2 / 4 ≤ ‖((x : ℂ) + a) * ((x : ℂ) + b)‖ := by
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

/-! ## 2. The Gamma ratio of step (vi) -/

/-- F(k) = Γ(a + k)Γ(b + k)/(Γ(c + k)Γ(d + k)). -/
def Fr (a b c d : ℂ) (k : ℕ) : ℂ :=
  Complex.Gamma (a + k) * Complex.Gamma (b + k) / (Complex.Gamma (c + k) * Complex.Gamma (d + k))

/-- No poles: e + m ≠ 0 for every m ∈ ℕ. -/
def NoPole (e : ℂ) : Prop := ∀ m : ℕ, e + m ≠ 0

lemma Gamma_add_ne_zero {e : ℂ} (he : NoPole e) (k : ℕ) : Complex.Gamma (e + k) ≠ 0 :=
  Complex.Gamma_ne_zero fun m h => he (k + m) (by push_cast; linear_combination h)

/-- The step: F(k) = F(k + 1)(1 + (cd − ab)/((k + a)(k + b))) when a + b = c + d. -/
lemma Fr_step {a b c d : ℂ} (hs : a + b = c + d) (ha : NoPole a) (hb : NoPole b) (hc : NoPole c)
    (hd : NoPole d) (k : ℕ) :
    Fr a b c d k = Fr a b c d (k + 1) * (1 + (c * d - a * b) / (((k : ℂ) + a) * ((k : ℂ) + b))) := by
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

/-- F(k) → 1 when a + b = c + d, from Mathlib's Gauss product. -/
lemma Fr_tendsto {a b c d : ℂ} (hs : a + b = c + d) (ha : NoPole a) (hb : NoPole b) (hc : NoPole c)
    (hd : NoPole d) : Tendsto (Fr a b c d) atTop (𝓝 1) := by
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

lemma Fr_tendsto_shift {a b c d : ℂ} (hs : a + b = c + d) (ha : NoPole a) (hb : NoPole b) (hc : NoPole c)
    (hd : NoPole d) (k : ℕ) : Tendsto (fun n => Fr a b c d (k + n)) atTop (𝓝 1) := by
  refine ((Fr_tendsto hs ha hb hc hd).comp (tendsto_add_atTop_nat k)).congr fun n => ?_
  simp only [Function.comp_apply, add_comm n k]

lemma natCast_add_eq (k n : ℕ) : ((k + n : ℕ) : ℂ) = (((k : ℝ) + n : ℝ) : ℂ) := by simp

/-- ‖q/((x + a)(x + b))‖ ≤ 4‖q‖/x² for x ≥ 1, 2‖a‖, 2‖b‖. -/
lemma norm_u_le {a b q : ℂ} {x : ℝ} (hx : 1 ≤ x) (ha : 2 * ‖a‖ ≤ x) (hb : 2 * ‖b‖ ≤ x) :
    ‖q / (((x : ℂ) + a) * ((x : ℂ) + b))‖ ≤ 4 * ‖q‖ * (1 / x ^ 2) := by
  have hx0 : 0 < x := by linarith
  have hge := norm_mul_add_ge ha hb
  rw [norm_div]
  calc ‖q‖ / ‖((x : ℂ) + a) * ((x : ℂ) + b)‖ ≤ ‖q‖ / (x ^ 2 / 4) :=
        div_le_div_of_nonneg_left (norm_nonneg _) (by positivity) hge
    _ = 4 * ‖q‖ * (1 / x ^ 2) := by ring

/-- ‖q/((x + a)(x + b)) − q/(x(x + 1))‖ ≤ 4‖q‖(‖1 − a − b‖ + ‖ab‖)/x³ for x ≥ 1, 2‖a‖, 2‖b‖. -/
lemma norm_e_le {a b q : ℂ} {x : ℝ} (hx : 1 ≤ x) (ha : 2 * ‖a‖ ≤ x) (hb : 2 * ‖b‖ ≤ x) :
    ‖q / (((x : ℂ) + a) * ((x : ℂ) + b)) - q / ((x : ℂ) * ((x : ℂ) + 1))‖ ≤
      4 * ‖q‖ * (‖1 - a - b‖ + ‖a * b‖) * (1 / x ^ 3) := by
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

/-- Σ_{n<N}‖u_n‖ ≤ 8‖q‖/k for the step's u_n = q/((k + n + a)(k + n + b)). -/
lemma sum_norm_u_le {a b q : ℂ} {k : ℕ} (hk : 1 ≤ (k : ℝ)) (hka : 2 * ‖a‖ ≤ k) (hkb : 2 * ‖b‖ ≤ k)
    (N : ℕ) : ∑ n ∈ range N, ‖q / ((((k + n : ℕ) : ℂ) + a) * (((k + n : ℕ) : ℂ) + b))‖ ≤ 8 * ‖q‖ / k := by
  calc ∑ n ∈ range N, ‖q / ((((k + n : ℕ) : ℂ) + a) * (((k + n : ℕ) : ℂ) + b))‖
      ≤ ∑ n ∈ range N, 4 * ‖q‖ * (1 / ((k : ℝ) + n) ^ 2) := by
        refine Finset.sum_le_sum fun n _ => ?_
        have hn := n.cast_nonneg (α := ℝ)
        rw [natCast_add_eq k n]
        exact norm_u_le (by linarith) (by linarith) (by linarith)
    _ = 4 * ‖q‖ * ∑ n ∈ range N, 1 / ((k : ℝ) + n) ^ 2 := by rw [Finset.mul_sum]
    _ ≤ 4 * ‖q‖ * (2 / k) := by gcongr; exact sum_inv_sq_le hk N
    _ = 8 * ‖q‖ / k := by ring

/-- The rate of the Gamma ratio: ‖F(k) − 1‖ ≤ exp(8‖cd − ab‖/k) − 1 for k ≥ 1, 2‖a‖, 2‖b‖. -/
theorem Fr_bound {a b c d : ℂ} (hs : a + b = c + d) (ha : NoPole a) (hb : NoPole b) (hc : NoPole c)
    (hd : NoPole d) {k : ℕ} (hk : 1 ≤ (k : ℝ)) (hka : 2 * ‖a‖ ≤ k) (hkb : 2 * ‖b‖ ≤ k) :
    ‖Fr a b c d k - 1‖ ≤ Real.exp (8 * ‖c * d - a * b‖ / k) - 1 := by
  have h := telescope_bound (fun n => Fr a b c d (k + n))
    (fun n => (c * d - a * b) / ((((k + n : ℕ) : ℂ) + a) * (((k + n : ℕ) : ℂ) + b)))
    (8 * ‖c * d - a * b‖ / k) (Fr_tendsto_shift hs ha hb hc hd k)
    (fun n => Fr_step hs ha hb hc hd (k + n)) (sum_norm_u_le hk hka hkb)
  simpa only [add_zero] using h

/-- The second order: ‖F(k) − 1 − (cd − ab)/k‖ ≤ (64‖q‖² + 8‖q‖(‖1 − a − b‖ + ‖ab‖))/k², q = cd − ab, for
k ≥ 1, 2‖a‖, 2‖b‖, 8‖q‖. -/
theorem Fr_bound2 {a b c d : ℂ} (hs : a + b = c + d) (ha : NoPole a) (hb : NoPole b) (hc : NoPole c)
    (hd : NoPole d) {k : ℕ} (hk : 1 ≤ (k : ℝ)) (hka : 2 * ‖a‖ ≤ k) (hkb : 2 * ‖b‖ ≤ k)
    (hkq : 8 * ‖c * d - a * b‖ ≤ k) :
    ‖Fr a b c d k - 1 - (c * d - a * b) / k‖ ≤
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

/-! ## 3. The paper's ratio Γ(k + α)Γ(k + β)/(Γ(k + 1)Γ(k + s + ½)) -/

/-- The ratio of step (vi), with α = (1 + s)/2, β = (2 + s)/2. -/
def ratio (s : ℂ) (k : ℕ) : ℂ := Fr ((1 + s) / 2) ((2 + s) / 2) 1 (s + 1 / 2) k

/-- The threshold k₀(s) past which the bounds hold. -/
def k0 (s : ℂ) : ℝ := 1 + ‖1 + s‖ + ‖2 + s‖ + 2 * ‖s * (1 - s)‖

lemma ratio_hyp {s : ℂ} (hs : s.im ≠ 0) :
    (1 + s) / 2 + (2 + s) / 2 = 1 + (s + 1 / 2) ∧ NoPole ((1 + s) / 2) ∧ NoPole ((2 + s) / 2) ∧ NoPole 1 ∧
      NoPole (s + 1 / 2) := by
  refine ⟨by ring, add_nat_ne_zero (by simpa using hs), add_nat_ne_zero (by simpa using hs), fun m => ?_,
    add_nat_ne_zero (by simpa using hs)⟩
  exact_mod_cast (by omega : 1 + m ≠ 0)

lemma ratio_q (s : ℂ) : 1 * (s + 1 / 2) - (1 + s) / 2 * ((2 + s) / 2) = s * (1 - s) / 4 := by ring

lemma norm_q (s : ℂ) : ‖s * (1 - s) / 4‖ = ‖s * (1 - s)‖ / 4 := by
  rw [norm_div]; norm_num

lemma k0_hyp {s : ℂ} {k : ℕ} (hk : k0 s ≤ k) :
    1 ≤ (k : ℝ) ∧ 2 * ‖(1 + s) / 2‖ ≤ k ∧ 2 * ‖(2 + s) / 2‖ ≤ k ∧ 8 * ‖s * (1 - s) / 4‖ ≤ k := by
  have h1 := norm_nonneg (1 + s)
  have h2 := norm_nonneg (2 + s)
  have h3 := norm_nonneg (s * (1 - s))
  unfold k0 at hk
  have e1 : 2 * ‖(1 + s) / 2‖ = ‖1 + s‖ := by rw [norm_div, Complex.norm_two]; ring
  have e2 : 2 * ‖(2 + s) / 2‖ = ‖2 + s‖ := by rw [norm_div, Complex.norm_two]; ring
  have e3 : 8 * ‖s * (1 - s) / 4‖ = 2 * ‖s * (1 - s)‖ := by rw [norm_q]; ring
  rw [e1, e2, e3]
  refine ⟨by linarith, by linarith, by linarith, by linarith⟩

/-- The rate O(1/k) of step (vi): ‖ratio − 1‖ ≤ exp(2‖s(1 − s)‖/k) − 1 for k ≥ k₀(s), Im s ≠ 0. -/
theorem ratio_bound {s : ℂ} (hs : s.im ≠ 0) {k : ℕ} (hk : k0 s ≤ k) :
    ‖ratio s k - 1‖ ≤ Real.exp (2 * ‖s * (1 - s)‖ / k) - 1 := by
  obtain ⟨hsum, ha, hb, hc, hd⟩ := ratio_hyp hs
  obtain ⟨hk1, hka, hkb, -⟩ := k0_hyp hk
  have h := Fr_bound hsum ha hb hc hd hk1 hka hkb
  rw [ratio_q, norm_q] at h
  unfold ratio
  calc _ ≤ _ := h
    _ = _ := by congr 2; ring

/-- The second order of step (vi): ‖ratio − 1 − s(1 − s)/(4k)‖ ≤ C₂(s)/k² for k ≥ k₀(s), Im s ≠ 0, with
C₂ = 4‖s(1 − s)‖² + 2‖s(1 − s)‖(‖1 + 2s‖/2 + ‖(1 + s)(2 + s)‖/4). -/
theorem ratio_second {s : ℂ} (hs : s.im ≠ 0) {k : ℕ} (hk : k0 s ≤ k) :
    ‖ratio s k - 1 - s * (1 - s) / (4 * k)‖ ≤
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

lemma eventually_k0 (s : ℂ) : ∀ᶠ k : ℕ in atTop, k0 s ≤ k :=
  (eventually_ge_atTop ⌈k0 s⌉₊).mono fun _ hk => Nat.ceil_le.1 hk

/-- Step (vi) as the paper states it: ratio − 1 = O(1/k). -/
theorem ratio_isBigO {s : ℂ} (hs : s.im ≠ 0) :
    (fun k : ℕ => ratio s k - 1) =O[atTop] (fun k : ℕ => 1 / (k : ℝ)) := by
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

/-- The 1/k term: ratio − 1 − s(1 − s)/(4k) = O(1/k²). -/
theorem ratio_second_isBigO {s : ℂ} (hs : s.im ≠ 0) :
    (fun k : ℕ => ratio s k - 1 - s * (1 - s) / (4 * k)) =O[atTop] (fun k : ℕ => 1 / (k : ℝ) ^ 2) := by
  refine IsBigO.of_bound
    (4 * ‖s * (1 - s)‖ ^ 2 + 2 * ‖s * (1 - s)‖ * (‖1 + 2 * s‖ / 2 + ‖(1 + s) * (2 + s)‖ / 4))
    ((eventually_k0 s).mono fun k hk => ?_)
  have hk0 : (0 : ℝ) < k := by linarith [(k0_hyp hk).1]
  rw [Real.norm_eq_abs, abs_of_pos (by positivity)]
  calc _ ≤ _ := ratio_second hs hk
    _ = _ := by ring

lemma not_isBigO_inv {q : ℂ} (hq : q ≠ 0) :
    ¬ (fun k : ℕ => q / (k : ℂ)) =O[atTop] (fun k : ℕ => 1 / (k : ℝ) ^ 2) := by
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

/-- Control: the 1/k term of the ratio is exactly s(1 − s)/(4k); no other coefficient leaves O(1/k²). -/
theorem control_ratio_coeff {s : ℂ} (hs : s.im ≠ 0) (c : ℂ) (hc : c ≠ s * (1 - s) / 4) :
    ¬ (fun k : ℕ => ratio s k - 1 - c / k) =O[atTop] (fun k : ℕ => 1 / (k : ℝ) ^ 2) := by
  intro h
  refine not_isBigO_inv (sub_ne_zero.2 hc.symm) ((h.sub (ratio_second_isBigO hs)).congr_left fun k => ?_)
  ring

/-- Control: the rate O(1/k) is sharp, ratio − 1 is not O(1/k²). -/
theorem control_ratio_rate {s : ℂ} (hs : s.im ≠ 0) :
    ¬ (fun k : ℕ => ratio s k - 1) =O[atTop] (fun k : ℕ => 1 / (k : ℝ) ^ 2) := by
  have hs0 : s ≠ 0 := fun h => hs (by simp [h])
  have hs1 : 1 - s ≠ 0 := fun h => hs (by rw [show s = 1 by linear_combination -h]; simp)
  have hq : (0 : ℂ) ≠ s * (1 - s) / 4 := fun h => (div_ne_zero (mul_ne_zero hs0 hs1) (by norm_num)) h.symm
  have h := control_ratio_coeff hs 0 hq
  simpa only [zero_div, sub_zero] using h

/-! ## 4. Step (iv) at leading order: the prefactor P(κ)(2ε)^β(1 + ε)^{−β}Γ(β) -/

/-- g(κ) = Γ(κ)/(Γ(κ − β)κ^β) for real κ. -/
def g (β : ℂ) (κ : ℝ) : ℂ := Complex.Gamma κ / (Complex.Gamma ((κ : ℂ) - β) * (κ : ℂ) ^ β)

lemma Gamma_sub_ne_zero {β : ℂ} (hβ : β.im ≠ 0) (x : ℝ) : Complex.Gamma ((x : ℂ) - β) ≠ 0 :=
  Complex.Gamma_ne_zero fun m h => hβ (by simpa using congrArg Complex.im h)

lemma ofReal_cpow_ne_zero {x : ℝ} (hx : 0 < x) (β : ℂ) : ((x : ℂ)) ^ β ≠ 0 := by
  rw [Ne, Complex.cpow_eq_zero_iff]; exact fun h => (Complex.ofReal_ne_zero.2 hx.ne') h.1

/-- g(κ) = g(κ + 1)(1 − β/κ)(1 + 1/κ)^β. -/
lemma g_step {β : ℂ} (hβ : β.im ≠ 0) {κ : ℝ} (hκ : 0 < κ) :
    g β κ = g β (κ + 1) * ((1 - β * ((1 / κ : ℝ) : ℂ)) * ((1 + 1 / κ : ℝ) : ℂ) ^ β) := by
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

/-- |u| ≤ (2‖β‖ + 8‖β‖²)t² for u = (1 − βt)(1 + t)^β − 1, 0 < t ≤ 1/2, 2‖β‖t ≤ 1. -/
lemma u_bound {β : ℂ} {t : ℝ} (ht0 : 0 < t) (ht : t ≤ 1 / 2) (hβt : 2 * ‖β‖ * t ≤ 1) :
    ‖(1 - β * (t : ℂ)) * ((1 + t : ℝ) : ℂ) ^ β - 1‖ ≤ (2 * ‖β‖ + 8 * ‖β‖ ^ 2) * t ^ 2 := by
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

/-- g(κ + n) → 1 as n → ∞, for κ > 1 and Im β ≠ 0. -/
lemma g_tendsto {β : ℂ} (hβ : β.im ≠ 0) {κ : ℝ} (hκ : 1 < κ) :
    Tendsto (fun n : ℕ => g β (κ + n)) atTop (𝓝 1) := by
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

/-- ‖g(κ) − 1‖ ≤ exp((4‖β‖ + 16‖β‖²)/κ) − 1 for κ ≥ 2, 2‖β‖ and Im β ≠ 0. -/
theorem g_bound {β : ℂ} (hβ : β.im ≠ 0) {κ : ℝ} (hκ : 2 ≤ κ) (hκβ : 2 * ‖β‖ ≤ κ) :
    ‖g β κ - 1‖ ≤ Real.exp ((4 * ‖β‖ + 16 * ‖β‖ ^ 2) / κ) - 1 := by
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

/-- κ = (1 + 1/ε)/2. -/
def kap (ε : ℝ) : ℝ := (1 + 1 / ε) / 2

/-- Step (iv)'s prefactor P(κ)(2ε)^β(1 + ε)^{−β}Γ(β), P = Γ(κ)/(Γ(β)Γ(κ − β)). -/
def Q (β : ℂ) (ε : ℝ) : ℂ :=
  Complex.Gamma (kap ε) / (Complex.Gamma β * Complex.Gamma ((kap ε : ℂ) - β)) * ((2 * ε : ℝ) : ℂ) ^ β *
    ((1 + ε : ℝ) : ℂ) ^ (-β) * Complex.Gamma β

lemma Gamma_ne_zero_of_im {β : ℂ} (hβ : β.im ≠ 0) : Complex.Gamma β ≠ 0 :=
  Complex.Gamma_ne_zero fun m h => hβ (by simp [h])

lemma kap_pos {ε : ℝ} (hε : 0 < ε) : 0 < kap ε := by unfold kap; positivity

/-- The prefactor is g(κ): 2ε/(1 + ε) = 1/κ. -/
lemma Q_eq {β : ℂ} (hβ : β.im ≠ 0) {ε : ℝ} (hε : 0 < ε) : Q β ε = g β (kap ε) := by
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

/-- ‖Q(ε) − 1‖ ≤ exp(2(4‖β‖ + 16‖β‖²)ε) − 1 for 0 < ε, 4ε ≤ 1, 4‖β‖ε ≤ 1 and Im β ≠ 0. -/
theorem Q_bound {β : ℂ} (hβ : β.im ≠ 0) {ε : ℝ} (hε : 0 < ε) (h1 : 4 * ε ≤ 1) (h2 : 4 * ‖β‖ * ε ≤ 1) :
    ‖Q β ε - 1‖ ≤ Real.exp (2 * (4 * ‖β‖ + 16 * ‖β‖ ^ 2) * ε) - 1 := by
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

/-- Step (iv) at leading order: P(κ)(2ε)^β(1 + ε)^{−β}Γ(β) = 1 + O(ε) as ε → 0⁺, for Im β ≠ 0. -/
theorem Q_isBigO {β : ℂ} (hβ : β.im ≠ 0) :
    (fun ε : ℝ => Q β ε - 1) =O[𝓝[>] 0] (fun ε : ℝ => ε) := by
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

theorem Q_tendsto {β : ℂ} (hβ : β.im ≠ 0) : Tendsto (Q β) (𝓝[>] 0) (𝓝 1) :=
  tendsto_sub_nhds_zero_iff.1 ((Q_isBigO hβ).trans_tendsto (tendsto_nhdsWithin_of_tendsto_nhds tendsto_id))

/-- The paper's case β = (2 + s)/2: the prefactor is 1 + O(ε) for Im s ≠ 0. -/
theorem prefactor_isBigO {s : ℂ} (hs : s.im ≠ 0) :
    (fun ε : ℝ => Q ((2 + s) / 2) ε - 1) =O[𝓝[>] 0] (fun ε : ℝ => ε) :=
  Q_isBigO (by simpa using hs)

/-- The prefactor without the factor 2: P(κ)ε^β(1 + ε)^{−β}Γ(β). -/
def Q0 (β : ℂ) (ε : ℝ) : ℂ :=
  Complex.Gamma (kap ε) / (Complex.Gamma β * Complex.Gamma ((kap ε : ℂ) - β)) * ((ε : ℝ) : ℂ) ^ β *
    ((1 + ε : ℝ) : ℂ) ^ (-β) * Complex.Gamma β

lemma Q0_mul (β : ℂ) {ε : ℝ} (hε : 0 < ε) : Q0 β ε * ((2 : ℝ) : ℂ) ^ β = Q β ε := by
  unfold Q0 Q
  rw [Complex.ofReal_mul, Complex.mul_cpow_ofReal_nonneg (by norm_num) hε.le]
  ring

/-- Control: without the factor 2 of (2ε)^β the prefactor tends to 2^{−β}, not 1, when Re β ≠ 0. -/
theorem control_no_two {β : ℂ} (hβ : β.im ≠ 0) (hre : β.re ≠ 0) : ¬ Tendsto (Q0 β) (𝓝[>] 0) (𝓝 1) := by
  intro h
  have h2 := h.mul_const (((2 : ℝ) : ℂ) ^ β)
  rw [one_mul] at h2
  have h3 : Tendsto (Q β) (𝓝[>] 0) (𝓝 (((2 : ℝ) : ℂ) ^ β)) :=
    h2.congr' (eventually_nhdsWithin_of_forall fun ε hε => Q0_mul β hε)
  have he := congrArg norm (tendsto_nhds_unique h3 (Q_tendsto hβ))
  rw [Complex.norm_cpow_eq_rpow_re_of_pos (by norm_num), norm_one] at he
  rcases lt_or_gt_of_ne hre with hneg | hpos
  · exact (Real.rpow_lt_one_of_one_lt_of_neg (by norm_num) hneg).ne he
  · exact (Real.one_lt_rpow (by norm_num) hpos).ne' he

end DSS.Proposition4Rate
