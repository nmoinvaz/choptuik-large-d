import DSS

/-!
#1135: 37 mutated statements under the proof scripts of the true ones in `DSS/Route3Split.lean` (the split of route 3's
one-step model, r_j = rint, P6_route3.md §10; the controls are not copied). This file must NOT compile. From `lean/`:

    lake env lean review/MustFail1135zc.lean      -- exit 1, with 45 errors (a script can fail at several steps)

It shows that those proof scripts do not close a false goal. Each mutated statement is false at the point its
docstring names. Made by the scratch script `mkmustfail1135zc.py`, which copies each true theorem and changes only its
statement.
-/

namespace DSS.Route3Split

open Complex Finset DSS.Route3 DSS.Route3Interior
open DSS.Route3Cancel (near far single r0 r1 r2 T1 Inputs)

noncomputable section

variable {ι : Type*} [Fintype ι]


/-- β in place of α: false at ω = λ = 0, 1/2 against 1. -/
theorem wrong_al_eq (w lam : ℝ) : Route3Cancel.al w lam = beta w lam := by
  simp only [Route3Cancel.al, alpha]; ring

/-- α in place of β: false at ω = λ = 0, 1 against 1/2. -/
theorem wrong_be_eq (w lam : ℝ) : Route3Cancel.be w lam = alpha w lam := by
  simp only [Route3Cancel.be, beta]; ring

/-- x = m + 1 in place of x = m: false at ω = λ = 0, m = 0, x = 1, 3/2 against 1/2. -/
theorem wrong_A_eq (w lam : ℝ) {x : ℂ} {m : ℕ} (h : x = m + 1) : Route3Cancel.A w lam x = a w lam m := by
  subst h; simp only [Route3Cancel.A, a, al_eq, be_eq]

/-- c_{j+1} in place of c_j: false at ω = ν = 1, j = 0, (2 + i)/4 against (4 + i)/8. -/
theorem wrong_cj_eq (w nu : ℝ) (j : ℕ) : Route3Cancel.cj w nu (j : ℂ) = cj w nu (j + 1) := by
  simp only [Route3Cancel.cj, cj, Complex.ofReal_natCast]; ring

/-- T_0 = 0 in place of 1: false for every ω, λ. -/
theorem wrong_T_zero' (w lam : ℝ) : T w lam 0 = 0 := prod_range_zero _

/-- a_{n+1} in place of a_n: false at ω = λ = 0, n = 0, 1/2 against 3/2. -/
theorem wrong_T_succ' (w lam : ℝ) (n : ℕ) : T w lam (n + 1) = T w lam n * a w lam (n + 1) := prod_range_succ _ _

/-- T_2 in place of T_1: false at ω = λ = 0, 1/2 against 3/4. -/
theorem wrong_T1_eq (w lam : ℝ) : T1 w lam = T w lam 2 := by
  simp only [T1, T, prod_range_one, a, al_eq, be_eq, Nat.cast_zero, zero_add, div_one]

/-- /16 in place of /8: false at u = v = 1, 1/8 against 1/16. -/
theorem wrong_lapG_one (u v : ℕ → ℂ) : lapG u v 1 = u 0 * v 0 / 16 := by
  simp [lapG]

/-- /8 in place of /16: false at u = v = 1, 1/8 against 1/4. -/
theorem wrong_lapG_two (u v : ℕ → ℂ) : lapG u v 2 = (u 0 * v 1 + u 1 * v 0) / 8 := by
  simp only [lapG, sum_range_succ, sum_range_zero]; push_cast; ring

/-- j ≥ 0 in place of j ≥ 1: false at j = 0, u = v = 1, 1/8 against 1/4. -/
theorem wrong_lapG_succ (u v : ℕ → ℂ) {j : ℕ} (hj : 0 ≤ j) :
    lapG u v (j + 1) = (u 0 * v j + u j * v 0 + ∑ l ∈ Ioo 0 j, u l * v (j - l)) / (8 * ((j : ℂ) + 1)) := by
  have hr : range (j + 1) = insert 0 (insert j (Ioo 0 j)) := by
    ext l; simp only [mem_range, mem_insert, mem_Ioo]; omega
  have m0 : (0 : ℕ) ∉ insert j (Ioo 0 j) := by simp only [mem_insert, mem_Ioo]; omega
  have m1 : j ∉ Ioo 0 j := by simp only [mem_Ioo]; omega
  rw [lapG, hr, sum_insert m0, sum_insert m1]
  simp only [Nat.add_sub_cancel, Nat.sub_zero, Nat.sub_self]
  push_cast; ring

/-- 8j in place of 8(j + 1) in the far-end term: false at c = 0, u = v = z = 1, j = 2, 3/8 against 5/12. -/
theorem wrong_split_sums (c : ℂ) (w lr : ℝ) (u v z : ℕ → ℂ) {j : ℕ} (hj : 2 ≤ j) :
    c * ∑ i ∈ Icc 1 j, lapG u v i * ((2 * ((j - i : ℕ) : ℂ) + 1 + lr * w * I) * z (j - i))
        + ∑ i ∈ Icc 1 (j + 1), lapG u v i * z (j + 1 - i)
      = bI c w lr u v z j
        + c * (u 0 * v 0 / 8) * ((2 * ((j - 1 : ℕ) : ℂ) + 1 + lr * w * I) * z (j - 1))
        + c * ((u 0 * v 1 + u 1 * v 0) / 16) * ((2 * ((j - 2 : ℕ) : ℂ) + 1 + lr * w * I) * z (j - 2))
        + u 0 * v 0 / 8 * z j + (u 0 * v 1 + u 1 * v 0) / 16 * z (j - 1)
        + (u 0 * v j + u j * v 0) / (8 * (j : ℂ)) * z 0 := by
  have h1 : Icc 1 j = insert 1 (insert 2 (Icc 3 j)) := by
    ext i; simp only [mem_insert, mem_Icc]; omega
  have h2 : Icc 1 (j + 1) = insert 1 (insert 2 (insert (j + 1) (Icc 3 j))) := by
    ext i; simp only [mem_insert, mem_Icc]; omega
  have m1 : (1 : ℕ) ∉ insert 2 (Icc 3 j) := by simp only [mem_insert, mem_Icc]; omega
  have m2 : (2 : ℕ) ∉ Icc 3 j := by simp only [mem_Icc]; omega
  have m3 : (1 : ℕ) ∉ insert 2 (insert (j + 1) (Icc 3 j)) := by simp only [mem_insert, mem_Icc]; omega
  have m4 : (2 : ℕ) ∉ insert (j + 1) (Icc 3 j) := by simp only [mem_insert, mem_Icc]; omega
  have m5 : j + 1 ∉ Icc 3 j := by simp only [mem_Icc]; omega
  rw [h1, h2, sum_insert m1, sum_insert m2, sum_insert m3, sum_insert m4, sum_insert m5, lapG_one, lapG_two,
    lapG_succ u v (by omega : 1 ≤ j), Nat.add_sub_cancel, Nat.sub_self, show j + 1 - 2 = j - 1 by omega, bI]
  ring

/-- +bI in place of −bI: false at ω = ν = λ = 0, d = 1, j = 2, where bI = 1/96. -/
theorem wrong_triple (w nu lp lq lr : ℝ) (dp dq dr : ℂ) {j : ℕ} (hj : 2 ≤ j) :
    -(cj w nu j * ∑ i ∈ Icc 1 j, lapG (Xf dp w lp) (Xf dq w lq) i
          * ((2 * ((j - i : ℕ) : ℂ) + 1 + lr * w * I) * Xf dr w lr (j - i))
        + ∑ i ∈ Icc 1 (j + 1), lapG (Xf dp w lp) (Xf dq w lq) i * Xf dr w lr (j + 1 - i)) / T w nu (j + 1)
      = near w nu lp lq lr dp dq dr j * rho w lr nu j + far w nu dp dq dr j * rho w lq nu j
        + far w nu dp dq dr j * rho w lp nu j
        + bI (cj w nu j) w lr (Xf dp w lp) (Xf dq w lq) (Xf dr w lr) j / T w nu (j + 1) := by
  rw [split_sums _ _ _ _ _ _ hj]
  obtain ⟨k, rfl⟩ : ∃ k, j = k + 2 := ⟨j - 2, by omega⟩
  have e1 : ((k + 2 : ℕ) : ℂ) - 1 = ((k + 1 : ℕ) : ℂ) := by push_cast; ring
  have e2 : ((k + 2 : ℕ) : ℂ) - 2 = ((k : ℕ) : ℂ) := by push_cast; ring
  simp only [near, far, r0, r1, r2, rho, T1_eq, A_eq w nu (rfl : ((k + 2 : ℕ) : ℂ) = _), A_eq w lr e1,
    A_eq w lr e2, ← cj_eq, show k + 2 - 1 = k + 1 by omega, show k + 2 - 2 = k by omega, Xf, T_zero']
  generalize bI (Route3Cancel.cj w nu ((k + 2 : ℕ) : ℂ)) w lr (Xf dp w lp) (Xf dq w lq) (Xf dr w lr) (k + 2) = B
  rw [T_succ' w nu (k + 2), T_succ' w lr (k + 1), T_succ' w lr k]
  have h1 := a_ne w nu (k + 2)
  have h2 := a_ne w lr (k + 1)
  have h3 := a_ne w lr k
  have h4 := T_ne w nu (k + 2)
  have h5 := T_ne w lr k
  have h6 : ((k + 2 : ℕ) : ℂ) + 1 ≠ 0 := by exact_mod_cast (k + 2).succ_ne_zero
  generalize Route3Cancel.cj w nu ((k + 2 : ℕ) : ℂ) = c
  field_simp
  push_cast
  ring

/-- a_{j+1} in place of a_j: false at ω = ν = 0, j = 0, 1/2 against 3/2. -/
theorem wrong_cj_mul (w nu : ℝ) (j : ℕ) : cj w nu j * (2 * (j : ℂ) + 1 + nu * w * I) = a w nu (j + 1) := by
  have h : (j : ℂ) + 1 ≠ 0 := by exact_mod_cast j.succ_ne_zero
  simp only [cj, a, alpha, beta, Complex.ofReal_natCast]
  field_simp
  ring

/-- −Sd in place of +Sd: false for one input of label 0 with d₀ = 1 and degree 0, every product kept, at ω = ν = 0, j =
0, −1/4 against 1/4. -/
theorem wrong_d3_step (M : Inputs ι) (w nu : ℝ) (j : ℕ) :
    d3 M w nu (j + 1) / T w nu (j + 1) - d3 M w nu j / T w nu j
      = -(cj w nu j * Ss M w nu j - Sd M w nu j) / T w nu (j + 1) := by
  have h1 := a_ne w nu j
  have h2 := T_ne w nu j
  have hc := cj_mul w nu j
  rw [d3, T_succ']
  field_simp
  linear_combination d3 M w nu j * hc

/-- κ_ψ = 2 in place of 1: false for one input of label 0 with d₀ = 1 and degree 0, every product kept, at ω = ν = 0, j
= 0, 3/8 against 3/4. -/
theorem wrong_single_step (M : Inputs ι) (w nu : ℝ) (j : ℕ) (r : ι) :
    E M w nu r * Xf (M.d r) w (M.lam r) (j + 1) / T w nu (j + 1) - E M w nu r * Xf (M.d r) w (M.lam r) j / T w nu j
      + (if M.lam r = nu then M.F2 nu r / 2 * M.d r * (((j : ℂ) + alpha w nu)⁻¹ + ((j : ℂ) + beta w nu)⁻¹)
        else 0)
      = single w nu (M.lam r) 1 2 (M.F2 nu r) (M.d r) j * rho w (M.lam r) nu j := by
  have h1 := a_ne w nu j
  have h2 := T_ne w nu j
  have h3 := a_ne w (M.lam r) j
  simp only [E, single, rho, Xf, T_succ', A_eq w _ (rfl : (j : ℂ) = _), al_eq, be_eq]
  split_ifs with h0 h0'
  · rw [show M.lam r = nu by linarith]
    field_simp
    ring
  · exact absurd (by linarith) h0'
  · exact absurd (by linarith) h0
  · field_simp
    ring

/-- c² in place of c: false for one input with every triple admissible, c = 2, x = 1, f = 1, g = k = 0, h = −2 (H
holds), −4 against −2. -/
theorem wrong_sum3_comb (M : Inputs ι) (nu : ℝ) (c x : ℂ) (f g h k : ι → ι → ι → ℂ)
    (H : ∀ p q r, M.adm nu p q r → -(c * f p q r + g p q r) / x = h p q r - k p q r / x) :
    -(c * c * (∑ p, ∑ q, ∑ r, if M.adm nu p q r then f p q r else 0)
        + ∑ p, ∑ q, ∑ r, if M.adm nu p q r then g p q r else 0) / x
      = (∑ p, ∑ q, ∑ r, if M.adm nu p q r then h p q r else 0)
        + -(∑ p, ∑ q, ∑ r, if M.adm nu p q r then k p q r else 0) / x := by
  simp only [mul_sum, ← sum_add_distrib, neg_div, sum_div, ← sum_neg_distrib]
  refine sum_congr rfl fun p _ => sum_congr rfl fun q _ => sum_congr rfl fun r _ => ?_
  split_ifs with hA
  · have := H p q r hA
    rw [neg_div] at this
    rw [this]
    ring
  · simp

/-- −r_j in place of +r_j: false for one input of label 0 with d₀ = 1 and degree 0, every product kept, at ω = ν = 0, j
= 2, where r_j = −1/180. -/
theorem wrong_split_terms (M : Inputs ι) (w nu : ℝ) {j : ℕ} (hj : 2 ≤ j) :
    dR M w nu j
      = (∑ p, ∑ q, ∑ r, if M.adm nu p q r then
            near w nu (M.lam p) (M.lam q) (M.lam r) (M.d p) (M.d q) (M.d r) j * rho w (M.lam r) nu j
              + far w nu (M.d p) (M.d q) (M.d r) j * rho w (M.lam q) nu j
              + far w nu (M.d p) (M.d q) (M.d r) j * rho w (M.lam p) nu j
          else 0)
        + ∑ r, single w nu (M.lam r) 1 1 (M.F2 nu r) (M.d r) j * rho w (M.lam r) nu j
        - rintM M w nu j := by
  have e : dR M w nu j = (d3 M w nu (j + 1) / T w nu (j + 1) - d3 M w nu j / T w nu j)
      + ∑ r, (E M w nu r * Xf (M.d r) w (M.lam r) (j + 1) / T w nu (j + 1)
          - E M w nu r * Xf (M.d r) w (M.lam r) j / T w nu j
          + (if M.lam r = nu then M.F2 nu r / 2 * M.d r * (((j : ℂ) + alpha w nu)⁻¹ + ((j : ℂ) + beta w nu)⁻¹)
            else 0)) := by
    simp only [dR, R, dpsi, sum_add_distrib, sum_sub_distrib]
    ring
  rw [e, d3_step, Ss, Sd, sum3_comb M nu _ _ _ _ _ _ fun p q r _ => triple w nu (M.lam p) (M.lam q) (M.lam r)
    (M.d p) (M.d q) (M.d r) hj]
  simp only [single_step, rintM]
  ring

/-- κ_ψ = 2 in place of 1: false for one input of label 0 with d₀ = 1 and degree 0, every product kept, at ω = ν = λ =
0, J = 3, where the sides differ by 15/224. -/
theorem wrong_Cg_lam (M : Inputs ι) (w nu fam : ℝ) (J : ℂ) : Cg M w nu M.lam fam J = M.C w nu 1 2 fam J := rfl

/-- G k p p r in place of G k p q r: false at ι = Fin 2, S = {0}, G k p q r = [p = 0 ∧ q = 1], 2 against 0. The
unused q is typed `q : ι`, so that the statement elaborates and the script fails. -/
theorem wrong_sum4_comm {κ : Type*} (S : Finset κ) (G : κ → ι → ι → ι → ℂ) :
    ∑ k ∈ S, ∑ p, ∑ q, ∑ r, G k p q r = ∑ p, ∑ q : ι, ∑ r, ∑ k ∈ S, G k p p r :=
  calc ∑ k ∈ S, ∑ p, ∑ q, ∑ r, G k p q r = ∑ p, ∑ k ∈ S, ∑ q, ∑ r, G k p q r := sum_comm
    _ = ∑ p, ∑ q, ∑ k ∈ S, ∑ r, G k p q r := sum_congr rfl fun _ _ => sum_comm
    _ = ∑ p, ∑ q, ∑ r, ∑ k ∈ S, G k p q r := sum_congr rfl fun _ _ => sum_congr rfl fun _ _ => sum_comm

/-- without hS: false at S = ∅ for one input of label 0 with d₀ = 1 and degree 0, every product kept, at ω = ν = 0, J =
3, ρ' = 1, where the left side is not 0. -/
theorem wrong_regroup {κ : Type*} [DecidableEq κ] (M : Inputs ι) (w nu : ℝ) (φ : ι → κ) (S : Finset κ)
    (hS : True) (ρ' : κ → ℂ) (J : ℂ) :
    (∑ p, ∑ q, ∑ r, if M.adm nu p q r then
          near w nu (M.lam p) (M.lam q) (M.lam r) (M.d p) (M.d q) (M.d r) J * ρ' (φ r)
            + far w nu (M.d p) (M.d q) (M.d r) J * ρ' (φ q)
            + far w nu (M.d p) (M.d q) (M.d r) J * ρ' (φ p)
        else 0)
      + ∑ r, single w nu (M.lam r) 1 1 (M.F2 nu r) (M.d r) J * ρ' (φ r)
      = ∑ k ∈ S, Cg M w nu φ k J * ρ' k := by
  have hk : ∀ (r : ι) (v : ℂ), ∑ k ∈ S, (if φ r = k then v else 0) * ρ' k = v * ρ' (φ r) := by
    intro r v
    simp only [ite_mul, zero_mul]
    rw [sum_ite_eq]
    simp only [hS r, ↓reduceIte]
  simp only [Cg, add_mul, sum_add_distrib, sum_mul]
  congr 1
  · rw [sum4_comm]
    refine sum_congr rfl fun p _ => sum_congr rfl fun q _ => sum_congr rfl fun r _ => ?_
    split_ifs
    · simp only [add_mul, sum_add_distrib, hk]
    · simp
  · rw [sum_comm]
    exact sum_congr rfl fun r _ => (hk r _).symm

/-- without hS: false at S = ∅ for one input of label 0 with d₀ = 1 and degree 0, every product kept, at ω = ν = 0, j =
2, where ΔR_j ≠ r_j. -/
theorem wrong_split_family (M : Inputs ι) (w nu : ℝ) (S : Finset ℝ) (hS : True) {j : ℕ} (hj : 2 ≤ j) :
    dR M w nu j = ∑ fam ∈ S, M.C w nu 1 1 fam j * rho w fam nu j + rintM M w nu j := by
  rw [split_terms M w nu hj, regroup M w nu M.lam S hS (fun fam => rho w fam nu j)]
  rfl

/-- ρ^ν in place of ρ^{λ_r}: false for the inputs M3 μ p at ν = μ = 3, p = 1, ω = 1, j = 2. -/
theorem wrong_split_index [DecidableEq ι] (M : Inputs ι) (w nu : ℝ) {j : ℕ} (hj : 2 ≤ j) :
    dR M w nu j = ∑ r, Cg M w nu id r j * rho w nu nu j + rintM M w nu j := by
  rw [split_terms M w nu hj]
  exact congrArg (· + rintM M w nu j) (regroup M w nu id univ (fun r => mem_univ r) (fun r => rho w (M.lam r) nu j) j)

/-- μ + 2 in place of μ: false at ν = μ = 3, (0, 1, 2), admissible with labels 1 − 1 + 3 = 3. -/
theorem wrong_adm_M3 (nu mu : ℝ) (p : ℂ) (a b c : Fin 3) : (M3 mu p).adm nu a b c ↔ (a, b, c) ∈ trip nu (mu + 2) := by
  simp only [Inputs.adm, M3, mem_trip, decide_eq_true_eq]
  exact and_comm

/-- 2p in place of p: false for the inputs M3 μ p at ν = μ = 3, p = 1, ω = 1, j = 3. -/
theorem wrong_rintM_M3 (w nu mu : ℝ) (p : ℂ) (j : ℕ) : rintM (M3 mu p) w nu j = rint w nu mu (2 * p) j := by
  simp only [rintM, rint, trip, sum_filter, Fintype.sum_prod_type]
  congr 2
  refine sum_congr rfl fun a _ => sum_congr rfl fun b _ => sum_congr rfl fun c _ => ?_
  have h := adm_M3 nu mu p a b c
  rw [mem_trip] at h
  split_ifs with h1 h2 h2
  · rfl
  · exact absurd (h.1 h1) h2
  · exact absurd (h.2 h2) h1
  · rfl

/-- ρ^{+1} in place of ρ^{−1}: false for the inputs M3 μ p at ν = μ = 3, p = 1, ω = 1, j = 2. -/
theorem wrong_split_M3 (w nu mu : ℝ) (p : ℂ) {j : ℕ} (hj : 2 ≤ j) :
    dR (M3 mu p) w nu j = Cg (M3 mu p) w nu id 0 j * rho w 1 nu j + Cg (M3 mu p) w nu id 1 j * rho w 1 nu j
      + Cg (M3 mu p) w nu id 2 j * rho w mu nu j + rint w nu mu p j := by
  rw [split_index _ w nu hj, rintM_M3, Fin.sum_univ_three]
  rfl

/-- a ≠ 0 in place of a ≠ 1: false at ν = 3, (0, 0, 2), admissible with labels 1 + 1 + 1 = 3. -/
theorem wrong_adm_minus (nu : ℝ) (p : ℂ) (a b c : Fin 3) (h : (M3 (nu - 2) p).adm nu a b c) : a ≠ 0 ∧ b ≠ 1 ∧ c ≠ 1 :=
  by
  rw [adm_M3, trip_minus] at h
  simp only [mem_insert, mem_singleton, Prod.mk.injEq] at h
  rcases h with ⟨rfl, rfl, rfl⟩ | ⟨rfl, rfl, rfl⟩ | ⟨rfl, rfl, rfl⟩ <;> decide

/-- a ≠ 1 in place of a ≠ 0: false at ν = 3, (1, 1, 2), admissible with labels −1 − 1 + 5 = 3. -/
theorem wrong_adm_plus (nu : ℝ) (p : ℂ) (a b c : Fin 3) (h : (M3 (nu + 2) p).adm nu a b c) : a ≠ 1 ∧ b ≠ 0 ∧ c ≠ 0 := by
  rw [adm_M3, trip_plus] at h
  simp only [mem_insert, mem_singleton, Prod.mk.injEq] at h
  rcases h with ⟨rfl, rfl, rfl⟩ | ⟨rfl, rfl, rfl⟩ | ⟨rfl, rfl, rfl⟩ <;> decide

/-- input 0 in place of 1: false at ν = 3, p = 1, where F²₂ = −i/2. -/
theorem wrong_F2_minus (nu : ℝ) (p : ℂ) : (M3 (nu - 2) p).F2 nu 0 = 0 := by
  refine sum_eq_zero fun a _ => sum_eq_zero fun b _ => ?_
  fin_cases a <;> fin_cases b <;> simp [M3, lab, deg] <;> intro h <;> linarith

/-- input 1 in place of 0: false at ν = 3, p = 1, where F²₄ = i/2. -/
theorem wrong_F2_plus (nu : ℝ) (p : ℂ) : (M3 (nu + 2) p).F2 nu 1 = 0 := by
  refine sum_eq_zero fun a _ => sum_eq_zero fun b _ => ?_
  fin_cases a <;> fin_cases b <;> simp [M3, lab, deg] <;> intro h <;> linarith

/-- F² = 1 in place of 0: false at ω = ν = λ_r = 0, κ_E = κ_ψ = 1, d = 1, J = 0, where the term is 3/2. -/
theorem wrong_single_F2_zero (w nu lr : ℝ) (kE kP dr J : ℂ) : single w nu lr kE kP 1 dr J = 0 := by
  simp [single]

/-- input 0 in place of 1: false at ν = 3, p = 1, ω = 1, J = 10. -/
theorem wrong_Cg_minus (w nu : ℝ) (p J : ℂ) : Cg (M3 (nu - 2) p) w nu id 0 J = 0 := by
  have h0 : ∀ a b c : Fin 3, (if (M3 (nu - 2) p).adm nu a b c then
      (if id c = 1 then near w nu ((M3 (nu - 2) p).lam a) ((M3 (nu - 2) p).lam b) ((M3 (nu - 2) p).lam c)
          ((M3 (nu - 2) p).d a) ((M3 (nu - 2) p).d b) ((M3 (nu - 2) p).d c) J else 0)
        + (if id b = 1 then far w nu ((M3 (nu - 2) p).d a) ((M3 (nu - 2) p).d b) ((M3 (nu - 2) p).d c) J else 0)
        + (if id a = 1 then far w nu ((M3 (nu - 2) p).d a) ((M3 (nu - 2) p).d b) ((M3 (nu - 2) p).d c) J else 0)
      else 0) = 0 := by
    intro a b c
    by_cases h : (M3 (nu - 2) p).adm nu a b c
    · obtain ⟨ha, hb, hc⟩ := adm_minus nu p a b c h
      simp only [id, ha, hb, hc, ↓reduceIte, add_zero, ite_self]
    · exact ite_eq_right h
  rw [Cg, sum_eq_zero fun a _ => sum_eq_zero fun b _ => sum_eq_zero fun c _ => h0 a b c, zero_add]
  simp [F2_minus, single_F2_zero]

/-- input 1 in place of 0: false at ν = 3, p = 1, ω = 1, J = 10. -/
theorem wrong_Cg_plus (w nu : ℝ) (p J : ℂ) : Cg (M3 (nu + 2) p) w nu id 1 J = 0 := by
  have h0 : ∀ a b c : Fin 3, (if (M3 (nu + 2) p).adm nu a b c then
      (if id c = 0 then near w nu ((M3 (nu + 2) p).lam a) ((M3 (nu + 2) p).lam b) ((M3 (nu + 2) p).lam c)
          ((M3 (nu + 2) p).d a) ((M3 (nu + 2) p).d b) ((M3 (nu + 2) p).d c) J else 0)
        + (if id b = 0 then far w nu ((M3 (nu + 2) p).d a) ((M3 (nu + 2) p).d b) ((M3 (nu + 2) p).d c) J else 0)
        + (if id a = 0 then far w nu ((M3 (nu + 2) p).d a) ((M3 (nu + 2) p).d b) ((M3 (nu + 2) p).d c) J else 0)
      else 0) = 0 := by
    intro a b c
    by_cases h : (M3 (nu + 2) p).adm nu a b c
    · obtain ⟨ha, hb, hc⟩ := adm_plus nu p a b c h
      simp only [id, ha, hb, hc, ↓reduceIte, add_zero, ite_self]
    · exact ite_eq_right h
  rw [Cg, sum_eq_zero fun a _ => sum_eq_zero fun b _ => sum_eq_zero fun c _ => h0 a b c, zero_add]
  simp [F2_plus, single_F2_zero]

/-- ρ^ν = 0 in place of 1: false for every ω, ν, j. -/
theorem wrong_rho_self (w nu : ℝ) (j : ℕ) : rho w nu nu j = 0 := div_self (T_ne w nu j)

/-- |s| = 2 in place of |s| = 1: false at ν = 3, j = 10, s = 2 with Lean's ω, where hW holds but 9‖ρ^2_10‖ > 3W
(split_check.py computes both). -/
theorem wrong_weight_pm (nu j : ℕ) (hnu : 1 ≤ nu) (hjn : max (2 * nu) 10 ≤ j) {s : ℝ} (hs : |s| = 2)
    (hW : (nu : ℝ) * ‖rho ω 1 nu (max (2 * nu) 10)‖ ≤ Wsup) :
    ‖rho ω s nu j‖ * (nu : ℝ) ^ 2 ≤ Wsup * nu := by
  have hnu' : (1 : ℝ) ≤ nu := by exact_mod_cast hnu
  have e : ‖rho ω s nu j‖ = ‖rho ω 1 nu j‖ := by
    simp only [rho, norm_div, norm_T_pm ω s hs, norm_T_pm ω 1 abs_one]
  have hm : ‖rho ω 1 nu j‖ ≤ ‖rho ω 1 nu (max (2 * nu) 10)‖ :=
    B2_anti ω 1 nu (by rw [abs_one, abs_of_nonneg (by linarith)]; exact hnu') hjn
  rw [e]
  nlinarith [norm_nonneg (rho ω 1 nu j)]

/-- |p| → p: false at ν = 3, j = 10, p = −1 with Lean's ω, where hC and hW hold (split_check.py computes both) and the
right side is negative. -/
theorem wrong_tail_split_minus (nu j : ℕ) (p : ℝ) (hnu : 3 ≤ nu) (hj : 10 ≤ j) (hjn : 2 * nu ≤ j)
    (hC : ∀ i, ‖![Cg (M3 ((nu : ℝ) - 2) p) ω nu id 2 j, Cg (M3 ((nu : ℝ) - 2) p) ω nu id 0 j] i‖
      ≤ ![56383 / 100000, 92291 / 100000] i * |p| * (nu : ℝ) ^ ![1, 2] i / (j : ℝ) ^ 2)
    (hW : (nu : ℝ) * ‖rho ω 1 nu (max (2 * nu) 10)‖ ≤ Wsup) :
    ‖dR (M3 ((nu : ℝ) - 2) p) ω nu j‖ ≤ 284492 / 10000 * p * nu / (j : ℝ) ^ 2 := by
  have hρ : ∀ i, ‖![rho ω ((nu : ℝ) - 2) nu j, rho ω 1 nu j] i‖ * (nu : ℝ) ^ ![1, 2] i ≤ ![1, Wsup] i * nu := by
    intro i
    fin_cases i
    · have := weight_minus ω nu (by exact_mod_cast (by omega : 1 ≤ nu)) j
      simp only [Fin.zero_eta, Fin.isValue, Matrix.cons_val_zero, pow_one, one_mul]
      nlinarith [(Nat.cast_nonneg nu : (0 : ℝ) ≤ nu)]
    · simpa using weight_pm nu j (by omega) (max_le hjn hj) abs_one hW
  rw [split_M3 _ _ _ _ (by omega : 2 ≤ j), Cg_minus, zero_mul, add_zero]
  convert tail_minus' nu j p hnu hj hjn _ _ hC hρ using 2
  simp only [Fin.sum_univ_two, Matrix.cons_val_zero, Matrix.cons_val_one]
  ring

/-- |p| → p: false at ν = 3, j = 10, p = −1 with Lean's ω, where hC and hW hold (split_check.py computes both) and the
right side is negative. -/
theorem wrong_tail_split_zero (nu j : ℕ) (p : ℝ) (hnu : 3 ≤ nu) (hj : 10 ≤ j) (hjn : 2 * nu ≤ j)
    (hC : ∀ i, ‖![Cg (M3 (nu : ℝ) p) ω nu id 2 j, Cg (M3 (nu : ℝ) p) ω nu id 1 j, Cg (M3 (nu : ℝ) p) ω nu id 0 j] i‖
      ≤ ![11028 / 10000, 10454 / 10000, 95300 / 100000] i * |p| * (nu : ℝ) ^ ![1, 2, 2] i / (j : ℝ) ^ 2)
    (hW : (nu : ℝ) * ‖rho ω 1 nu (max (2 * nu) 10)‖ ≤ Wsup) :
    ‖dR (M3 (nu : ℝ) p) ω nu j‖ ≤ 568735 / 10000 * p * nu / (j : ℝ) ^ 2 := by
  have hρ : ∀ i, ‖![rho ω nu nu j, rho ω (-1) nu j, rho ω 1 nu j] i‖ * (nu : ℝ) ^ ![1, 2, 2] i
      ≤ ![1, Wsup, Wsup] i * nu := by
    intro i
    fin_cases i
    · simp [rho_self]
    · simpa using weight_pm nu j (by omega) (max_le hjn hj) (by rw [abs_neg, abs_one]) hW
    · simpa using weight_pm nu j (by omega) (max_le hjn hj) abs_one hW
  rw [split_M3 _ _ _ _ (by omega : 2 ≤ j)]
  convert tail_zero' nu j p hnu hj hjn _ _ hC hρ using 2
  simp only [Fin.sum_univ_three, Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val_two, Matrix.head_cons,
    Matrix.tail_cons]
  ring

/-- |p| → p: false at ν = 3, j = 10, p = −1 with Lean's ω, where hC and hW hold (split_check.py computes both) and the
right side is negative. -/
theorem wrong_tail_split_plus (nu j : ℕ) (p : ℝ) (hnu : 3 ≤ nu) (hj : 10 ≤ j) (hjn : 2 * nu ≤ j)
    (hC : ∀ i, ‖![Cg (M3 ((nu : ℝ) + 2) p) ω nu id 2 j, Cg (M3 ((nu : ℝ) + 2) p) ω nu id 1 j] i‖
      ≤ ![11776 / 10000, 26324 / 10000] i * |p| * (nu : ℝ) ^ ![1, 2] i / (j : ℝ) ^ 2)
    (hW : (nu : ℝ) * ‖rho ω 1 nu (max (2 * nu) 10)‖ ≤ Wsup) :
    ‖dR (M3 ((nu : ℝ) + 2) p) ω nu j‖ ≤ 4766110 * p * nu / (j : ℝ) ^ 2 := by
  have hρ : ∀ i, ‖![rho ω ((nu : ℝ) + 2) nu j, rho ω (-1) nu j] i‖ * (nu : ℝ) ^ ![1, 2] i
      ≤ ![Psup, Wsup] i * nu := by
    intro i
    fin_cases i
    · simpa using weight_plus nu j hnu
    · simpa using weight_pm nu j (by omega) (max_le hjn hj) (by rw [abs_neg, abs_one]) hW
  rw [split_M3 _ _ _ _ (by omega : 2 ≤ j), Cg_plus, zero_mul, zero_add]
  convert tail_plus' nu j p hnu hj hjn _ _ hC hρ using 2
  simp only [Fin.sum_univ_two, Matrix.cons_val_zero, Matrix.cons_val_one]
  ring

end

end DSS.Route3Split
