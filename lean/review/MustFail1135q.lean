import DSS

/-!
#1135: 62 mutated statements under the proof scripts of the true ones in `DSS/DarbouxSigma.lean` (row 16 of
proof/FORMAL.md, the Darboux telescoping of σ₁, D_entire.md §6; the controls are not copied). This file must NOT
compile. From `lean/`:

    lake env lean review/MustFail1135q.lean      -- exit 1, with 72 errors (a script can fail at several steps)

It shows that those proof scripts do not close a false goal. Each mutated statement is false at the point its
docstring names. Made by the scratch script `mkmustfail1135q.py`, which copies each true theorem and
changes only its statement.
-/

namespace DSS.DarbouxSigma

open Complex Filter Topology Finset DSS.Route3Cancel

noncomputable section

/-- 0 ≤ Re z in place of 0 < Re z: false at z = 0, m = 0. -/
theorem wrong_ne_neg_nat {z : ℂ} (h : 0 ≤ z.re) (m : ℕ) : z ≠ -(m : ℂ) := by
  intro e
  have hm : (0 : ℝ) ≤ m := Nat.cast_nonneg m
  rw [e] at h
  simp only [neg_re, natCast_re] at h
  linarith

/-- 0 ≤ Re c in place of 0 < Re c: false at c = 0, l = 0. -/
theorem wrong_nat_add_ne {c : ℂ} (h : 0 ≤ c.re) (l : ℕ) : (l : ℂ) + c ≠ 0 := by
  intro e
  have hl : (0 : ℝ) ≤ l := Nat.cast_nonneg l
  have := congrArg re e
  simp only [add_re, natCast_re, zero_re] at this
  linarith

/-- l an integer: false at l = −1, where l + 1 = 0 and Lean's x/0 = 0. -/
theorem wrong_A_ne (w lam : ℝ) (l : ℤ) : A w lam l ≠ 0 := by
  have h1 := nat_add_ne (c := al w lam) (by simp) l
  have h2 := nat_add_ne (c := be w lam) (by simp) l
  have h3 := nat_add_ne (c := 1) (by simp) l
  simp only [A]
  exact div_ne_zero (mul_ne_zero h1 h2) h3

/-- T₀ = 0 in place of 1: false for every ω, λ. -/
theorem wrong_T_zero (w lam : ℝ) : T w lam 0 = 0 := rfl

/-- a_{l+1} in place of a_l: false at ω = 0, λ = 1, l = 0, where a_m = m + 1/2: 3/2 against 1/2. -/
theorem wrong_T_succ (w lam : ℝ) (l : ℕ) : T w lam (l + 1) = T w lam l * A w lam (l + 1) := rfl

/-- ≠ 1 in place of ≠ 0: false at l = 0, where T₀ = 1. -/
theorem wrong_T_ne (w lam : ℝ) (l : ℕ) : T w lam l ≠ 1 := by
  induction l with
  | zero => simp [T]
  | succ n ih => rw [T_succ]; exact mul_ne_zero ih (A_ne w lam n)

/-- (β)_j² in place of (α)_j(β)_j: false at ω = 0, λ = 1, j = 1, where α = 1/2, β = 1 and T₁ = 1/2. -/
theorem wrong_T_eq_poch (w lam : ℝ) (j : ℕ) :
    T w lam j = (ascPochhammer ℂ j).eval (be w lam) * (ascPochhammer ℂ j).eval (be w lam) / (j.factorial : ℂ) := by
  induction j with
  | zero => simp [T]
  | succ n ih =>
    have h1 : ((n : ℂ) + 1) ≠ 0 := nat_add_ne (c := 1) (by simp) n
    have hf : (n.factorial : ℂ) ≠ 0 := by exact_mod_cast n.factorial_ne_zero
    rw [T_succ, ih, ascPochhammer_succ_eval, ascPochhammer_succ_eval, Nat.factorial_succ]
    simp only [A]
    push_cast
    field_simp
    ring

/-- K_ω ≠ K₀ in place of K_ω ≠ 0: false at ω = 0. -/
theorem wrong_K_ne (w : ℝ) : K w ≠ K 0 :=
  inv_ne_zero (mul_ne_zero (Gamma_ne_zero_of_re_pos (by simp)) (Gamma_ne_zero_of_re_pos (by simp)))

/-- 2K in place of K: false at j = 0, where base₀T₀ = K ≠ 0. -/
theorem wrong_base_mul_T (w : ℝ) (j : ℕ) : base w j * T w 1 j = 2 * K w := by
  have ha := Gamma_add_nat_div_Gamma_eq (n := j) (al w 1) (fun k => ne_neg_nat (by simp) k)
  have hb := Gamma_add_nat_div_Gamma_eq (n := j) (be w 1) (fun k => ne_neg_nat (by simp) k)
  have ga : Gamma (al w 1) ≠ 0 := Gamma_ne_zero_of_re_pos (by simp)
  have gb : Gamma (be w 1) ≠ 0 := Gamma_ne_zero_of_re_pos (by simp)
  have gaj : Gamma (al w 1 + j) ≠ 0 := Gamma_ne_zero_of_re_pos (by simp; positivity)
  have gbj : Gamma (be w 1 + j) ≠ 0 := Gamma_ne_zero_of_re_pos (by simp; positivity)
  have hf : (j.factorial : ℂ) ≠ 0 := by exact_mod_cast j.factorial_ne_zero
  rw [div_eq_iff ga] at ha
  rw [div_eq_iff gb] at hb
  have pa : (ascPochhammer ℂ j).eval (al w 1) ≠ 0 := fun e => gaj (by rw [ha, e, zero_mul])
  have pb : (ascPochhammer ℂ j).eval (be w 1) ≠ 0 := fun e => gbj (by rw [hb, e, zero_mul])
  rw [base, K, T_eq_poch, Gamma_nat_eq_factorial, ha, hb]
  field_simp

/-- d₀ = 1 in place of d₀ = 0: false at t = a = d = 1, b = 0, j = 0, where the sum is empty. -/
theorem wrong_darboux {t al b d : ℕ → ℂ} (ht : ∀ j, t (j + 1) = al j * t j) (hne : ∀ j, t j ≠ 0)
    (hd0 : d 0 = 1) (hd : ∀ j, d (j + 1) = al j * d j - b j) (j : ℕ) :
    d j = -t j * ∑ i ∈ range j, b i / t (i + 1) := by
  induction j with
  | zero => simp [hd0]
  | succ n ih =>
    have h := hne (n + 1)
    rw [hd, ih, sum_range_succ]
    field_simp
    rw [ht]
    ring

/-- +b_j in place of −b_j: false at j = 0, where b₀ = −3i/8. -/
theorem wrong_d3_succ (w : ℝ) (j : ℕ) : d3 w (j + 1) = A w 1 j * d3 w j + bj w j := by
  have h1 : ((j : ℂ) + 1) ≠ 0 := nat_add_ne (c := 1) (by simp) j
  simp only [d3, bj, cj, A, al, be]
  push_cast
  field_simp
  ring

/-- T_j in place of −T_j: false at j = 1, where d̃³₁ = −b₀ = 3i/8. -/
theorem wrong_d3_eq (w : ℝ) (j : ℕ) : d3 w j = T w 1 j * ∑ i ∈ range j, bj w i / T w 1 (i + 1) :=
  darboux (al := fun j => A w 1 j) (fun j => by rw [T_succ, mul_comm]) (T_ne w 1) rfl (d3_succ w) j

/-- K T_j in place of K/T_j: false at ω = 0, j = 1, where T₁ = 1/2. -/
theorem wrong_base_eq (w : ℝ) (j : ℕ) : base w j = K w * T w 1 j := by
  rw [eq_div_iff (T_ne w 1 j), base_mul_T]

/-- d₀⁺ = −i in place of d₀⁻ = i: false at ω = 1, j = 0, where E₂ρ₀ = 1/(8i). -/
theorem wrong_R_div_K (w : ℝ) (j : ℕ) :
    R w j / K w = -∑ i ∈ range j, bj w i / T w 1 (i + 1) + E2 w * dz 1 * rho w j
      + 1 / 4 * dz 1 * (digamma (al w 1 + j) + digamma (be w 1 + j)) := by
  have hK := K_ne w
  have hT := T_ne w 1 j
  rw [R, base_eq, d3_eq, rho, d1]
  field_simp

/-- h₂ = 1/2 in place of 1/4: false at ω = 0, j = 0, where 1/α + 1/β = 3. -/
theorem wrong_dR (w : ℝ) (j : ℕ) :
    (R w (j + 1) - R w j) / K w = -(bj w j / T w 1 (j + 1)) + E2 w * dz (-1) * (rho w (j + 1) - rho w j)
      + 1 / 2 * dz 1 * ((al w 1 + j)⁻¹ + (be w 1 + j)⁻¹) := by
  have ha := digamma_apply_add_one (al w 1 + j) (ne_neg_nat (by simp; positivity))
  have hb := digamma_apply_add_one (be w 1 + j) (ne_neg_nat (by simp; positivity))
  rw [sub_div, R_div_K, R_div_K, sum_range_succ]
  push_cast
  rw [← add_assoc, ← add_assoc, ha, hb]
  ring

/-- a_j/a⁻_j in place of a⁻_j/a_j: false at ω = 1, j = 0, where a⁻₀/a₀ = (−4 − 3i)/5 is not ±1. -/
theorem wrong_rho_succ (w : ℝ) (j : ℕ) : rho w (j + 1) = rho w j * (A w 1 j / A w (-1) j) := by
  have h1 := T_ne w 1 j
  have h2 := A_ne w 1 j
  simp only [rho, T_succ]
  field_simp

/-- 2J + 1/2 in place of 2J + 3/2: false at ω = 1, J = 0, where a⁻₀ − a₀ = −3i/2. -/
theorem wrong_A_sub (w : ℝ) (J : ℂ) (hJ : J + 1 ≠ 0) : A w (-1) J - A w 1 J = -I * w * (2 * J + 1 / 2) / (J + 1) := by
  simp only [A, al, be]
  push_cast
  field_simp
  ring

/-- 2j + 1/2 in place of 2j + 3/2: false at ω = 1, j = 0, where ρ₀ = 1. -/
theorem wrong_rho_step (w : ℝ) (j : ℕ) :
    rho w (j + 1) - rho w j = -I * w * (2 * j + 1 / 2) / ((j + al w 1) * (j + be w 1)) * rho w j := by
  have h1 : ((j : ℂ) + 1) ≠ 0 := nat_add_ne (c := 1) (by simp) j
  have ha : ((j : ℂ) + al w 1) ≠ 0 := nat_add_ne (by simp) j
  have hb : ((j : ℂ) + be w 1) ≠ 0 := nat_add_ne (by simp) j
  rw [rho_succ, show rho w j * (A w (-1) j / A w 1 j) - rho w j = rho w j * ((A w (-1) j - A w 1 j) / A w 1 j) by
    have := A_ne w 1 j; field_simp, A_sub w j h1]
  simp only [A]
  field_simp

/-- no conjugate: false at ω = 1, l = 0, where a₀ = (1 + 3i)/4 and a⁻₀ = (1 − 3i)/4. -/
theorem wrong_A_conj (w : ℝ) (l : ℕ) : A w (-1) l = A w 1 l := by
  simp only [A, al, be, map_div₀, map_mul, map_add, map_natCast, map_one, map_ofNat, conj_I, conj_ofReal]
  push_cast
  ring

/-- no conjugate: false at ω = 1, j = 1, where T₁ = (1 + 3i)/4. -/
theorem wrong_T_conj (w : ℝ) (j : ℕ) : T w (-1) j = T w 1 j := by
  induction j with
  | zero => simp [T]
  | succ n ih => rw [T_succ, T_succ, ih, A_conj, map_mul]

/-- |ρ_j| = 2 in place of 1: false at j = 0, where ρ₀ = 1. -/
theorem wrong_norm_rho (w : ℝ) (j : ℕ) : ‖rho w j‖ = 2 := by
  rw [rho, norm_div, T_conj, norm_conj]
  exact div_self (norm_ne_zero_iff.mpr (T_ne w 1 j))

/-- 1 ≤ j in place of 2 ≤ j: false at j = 1, {1} against {1, 2}. -/
theorem wrong_Icc_one {j : ℕ} (hj : 1 ≤ j) : Icc 1 j = insert 1 (insert 2 (Icc 3 j)) := by
  ext i; simp; omega

/-- j + 2 in place of j + 1: false at j = 2, {1, 2, 3} against {1, 2, 4}. -/
theorem wrong_Icc_one_succ {j : ℕ} (hj : 2 ≤ j) : Icc 1 (j + 1) = insert 1 (insert 2 (insert (j + 2) (Icc 3 j))) := by
  ext i; simp; omega

/-- Ioo 1 j in place of Ioo 0 j: false at j = 2, {0, 1, 2} against {0, 2}. -/
theorem wrong_range_ends {j : ℕ} (hj : 1 ≤ j) : range (j + 1) = insert 0 (insert j (Ioo 1 j)) := by
  ext i; simp; omega

/-- −r_j in place of +r_j: false at ω = 0, j = 2, where r₂ = −i/48. -/
theorem wrong_bj_split (w : ℝ) {j : ℕ} (hj : 2 ≤ j) : bj w j = sel w j - rest w j := by
  have hg0 : g0 w (j + 1) = ((d1 w 1 0 * d1 w (-1) j + d1 w (-1) 0 * d1 w 1 j)
      + ((d1 w 1 j * d1 w (-1) 0 + d1 w (-1) j * d1 w 1 0)
      + ∑ l ∈ Ioo 0 j, (d1 w 1 l * d1 w (-1) (j - l) + d1 w (-1) l * d1 w 1 (j - l)))) / (8 * (j + 1)) := by
    rw [g0, range_ends (by omega), sum_insert (by simp; omega), sum_insert (by simp)]
    have e : ∀ l, j + 1 - 1 - l = j - l := fun l => by omega
    simp only [e, Nat.sub_zero, Nat.sub_self]
    push_cast
    ring
  have hg2 : g2 w (j + 1) = ((d1 w 1 0 * d1 w 1 j) + ((d1 w 1 j * d1 w 1 0)
      + ∑ l ∈ Ioo 0 j, d1 w 1 l * d1 w 1 (j - l))) / (8 * (j + 1)) := by
    rw [g2, range_ends (by omega), sum_insert (by simp; omega), sum_insert (by simp)]
    have e : ∀ l, j + 1 - 1 - l = j - l := fun l => by omega
    simp only [e, Nat.sub_zero, Nat.sub_self]
    push_cast
    ring
  rw [bj, Ss, Sd, Icc_one hj, Icc_one_succ hj, sum_insert (by simp), sum_insert (by simp),
    sum_insert (by simp; omega), sum_insert (by simp; omega), sum_insert (by simp), Nat.sub_self, hg0, hg2,
    show j + 1 - 1 = j by omega, show j + 1 - 2 = j - 1 by omega, sel, rest]
  ring

/-- a_{n+2} in place of a_{n+1}: false at ω = 0, λ = 1, n = 0, where a_m = m + 1/2. -/
theorem wrong_T_add2 (w lam : ℝ) (n : ℕ) : T w lam (n + 2) = T w lam n * A w lam n * A w lam (n + 2) := by
  rw [show n + 2 = (n + 1) + 1 from rfl, T_succ, T_succ]
  push_cast
  ring

/-- a_{n+3} in place of a_{n+2}: false at ω = 0, λ = 1, n = 0, where a_m = m + 1/2. -/
theorem wrong_T_add3 (w lam : ℝ) (n : ℕ) :
    T w lam (n + 3) = T w lam n * A w lam n * A w lam (n + 1) * A w lam (n + 3) := by
  rw [show n + 3 = (n + 2) + 1 from rfl, T_succ, T_add2]
  push_cast
  ring

/-- 1/16 in place of 1/8: false for every ω, where g^{[0]}_1 = 1/4. -/
theorem wrong_g0_one (w : ℝ) : g0 w 1 = (d1 w 1 0 * d1 w (-1) 0 + d1 w (-1) 0 * d1 w 1 0) / 16 := by
  simp [g0]

/-- 1/8 in place of 1/16: false at ω = 0, where g^{[0]}_2 = 1/8. -/
theorem wrong_g0_two (w : ℝ) : g0 w 2 = ((d1 w 1 0 * d1 w (-1) 1 + d1 w (-1) 0 * d1 w 1 1)
    + (d1 w 1 1 * d1 w (-1) 0 + d1 w (-1) 1 * d1 w 1 0)) / 8 := by
  simp only [g0, sum_range_succ, sum_range_zero]
  norm_num

/-- 1/16 in place of 1/8: false for every ω, where g^{[2]}_1 = −1/8. -/
theorem wrong_g2_one (w : ℝ) : g2 w 1 = d1 w 1 0 * d1 w 1 0 / 16 := by
  simp [g2]

/-- 1/8 in place of 1/16: false at ω = 0, where g^{[2]}_2 = −1/16. -/
theorem wrong_g2_two (w : ℝ) : g2 w 2 = (d1 w 1 0 * d1 w 1 1 + d1 w 1 1 * d1 w 1 0) / 8 := by
  simp only [g2, sum_range_succ, sum_range_zero]
  norm_num

/-- d₀⁺ in place of d₀⁻: false at ω = 1, j = 2, where E₂(ρ₃ − ρ₂) ≠ 0. -/
theorem wrong_sel_eq (w : ℝ) {j : ℕ} (hj : 2 ≤ j) :
    -(sel w j / T w 1 (j + 1)) + E2 w * dz 1 * (rho w (j + 1) - rho w j)
      + 1 / 4 * dz 1 * ((al w 1 + j)⁻¹ + (be w 1 + j)⁻¹) = symF w j + rho w j * symG w j := by
  obtain ⟨n, rfl⟩ : ∃ n, j = n + 2 := ⟨j - 2, by omega⟩
  have hX := T_ne w 1 n
  have hY := T_ne w (-1) n
  have q0 := A_ne w 1 0
  have q1 := A_ne w (-1) 0
  have p0 := A_ne w 1 n
  have p1 := A_ne w 1 (n + 1)
  have p2 := A_ne w 1 (n + 2)
  have m0 := A_ne w (-1) n
  have m1 := A_ne w (-1) (n + 1)
  have m2 := A_ne w (-1) (n + 2)
  have ha := nat_add_ne (c := al w 1) (by simp) (n + 2)
  have hb := nat_add_ne (c := be w 1) (by simp) (n + 2)
  have h3 : (n : ℂ) + 2 + 1 ≠ 0 := by exact_mod_cast Nat.succ_ne_zero (n + 2)
  push_cast at q0 q1 p1 p2 m1 m2 ha hb
  simp only [sel, show n + 2 - 1 = n + 1 by omega, show n + 2 - 2 = n by omega, g0_one, g0_two, g2_one, g2_two,
    rho, d1, s1, dz, symF, symG, cj, T_succ, T_zero]
  push_cast
  rw [show (n : ℂ) + 2 - 1 = n + 1 by ring, show (n : ℂ) + 2 - 2 = n by ring,
    show (1 : ℂ) / (8 * I * w) = E2 w from rfl]
  simp only [al, be, ofReal_one, mul_one, one_mul] at ha hb ⊢
  field_simp
  ring

/-- +r_j in place of −r_j: false at ω = 0, j = 2, where r₂ = −i/48. -/
theorem wrong_split (w : ℝ) {j : ℕ} (hj : 2 ≤ j) :
    (R w (j + 1) - R w j) / K w = symF w j + rho w j * symG w j + rest w j / T w 1 (j + 1) := by
  rw [dR, bj_split w hj, ← sel_eq w hj, add_div]
  ring

/-- limit 1 in place of 0: false at ω = 1 (limits are unique). -/
theorem wrong_cancel_exact (w : ℝ) (hw : w ≠ 0) :
    Tendsto (fun j : ℕ => (j : ℂ) * ((R w (j + 1) - R w j) / K w + rest w j / T w 1 (j + 1))) atTop (𝓝 1) := by
  have hF := bg.cancel_nat w 1 hw 1
  have hG := bg.cancel_nat w 1 hw (-1)
  simp only [h1_symF, h1_symG] at hF hG
  have hG' : Tendsto (fun j : ℕ => rho w j * ((j : ℂ) * symG w j)) atTop (𝓝 0) := by
    rw [tendsto_zero_iff_norm_tendsto_zero] at hG ⊢
    simpa only [norm_mul, norm_rho, one_mul] using hG
  have h := hF.add hG'
  rw [add_zero] at h
  refine h.congr' ?_
  filter_upwards [eventually_ge_atTop 2] with j hj
  rw [split w hj]
  ring

/-- x ≤ 1 in place of x < 1: false at ω = 0, x = 1, where a factor is ω. -/
theorem wrong_DFx_ne (w : ℝ) {x : ℝ} (h0 : 0 ≤ x) (h1 : x ≤ 1) : DFx w x ≠ 0 := by
  simp only [DFx]
  refine mul_ne_zero (mul_ne_zero (mul_ne_zero (mul_ne_zero (mul_ne_zero two_ne_zero ?_) ?_) ?_) ?_) ?_ <;>
    intro e <;> have := congrArg im e <;> simp at this <;> linarith

/-- x ≤ 1 in place of x < 1: false at ω = 0, x = 1, where a factor is ω. -/
theorem wrong_DGx_ne (w : ℝ) {x : ℝ} (h0 : 0 ≤ x) (h1 : x ≤ 1) : DGx w x ≠ 0 := by
  simp only [DGx]
  refine mul_ne_zero (mul_ne_zero (mul_ne_zero (mul_ne_zero (mul_ne_zero (by norm_num) ?_) ?_) ?_) ?_) ?_ <;>
    intro e <;> have := congrArg im e <;> simp at this <;> linarith

/-- i⁸ = i in place of 1: false (the line is broken one term earlier to fit 120 columns). -/
theorem wrong_I_pows : I ^ 2 = -1 ∧ I ^ 3 = -I ∧ I ^ 4 = 1 ∧ I ^ 5 = I ∧ I ^ 6 = -1 ∧ I ^ 7 = -I ∧ I ^ 8 = I ∧
    I ^ 9 = I ∧ I ^ 10 = -1 ∧ I ^ 11 = -I ∧ I ^ 12 = 1 := by
  have h4 : I ^ 4 = 1 := I_pow_four
  have h8 : I ^ 8 = 1 := by rw [show (8 : ℕ) = 4 * 2 from rfl, pow_mul, h4, one_pow]
  have h12 : I ^ 12 = 1 := by rw [show (12 : ℕ) = 4 * 3 from rfl, pow_mul, h4, one_pow]
  refine ⟨I_sq, ?_, h4, ?_, ?_, ?_, h8, ?_, ?_, ?_, h12⟩
  · rw [pow_succ, I_sq]; ring
  · rw [pow_succ, h4, one_mul]
  · rw [show (6 : ℕ) = 4 + 2 from rfl, pow_add, h4, I_sq, one_mul]
  · rw [show (7 : ℕ) = 4 + 2 + 1 from rfl, pow_add, pow_add, h4, I_sq]; ring
  · rw [pow_succ, h8, one_mul]
  · rw [show (10 : ℕ) = 8 + 2 from rfl, pow_add, h8, I_sq, one_mul]
  · rw [show (11 : ℕ) = 8 + 2 + 1 from rfl, pow_add, pow_add, h8, I_sq]; ring

set_option maxHeartbeats 800000 in
set_option maxRecDepth 20000 in
/-- 2N in place of N: false at ω = 0, n = 0, where N(0, 1/2) = 27. -/
theorem wrong_symF_x (w : ℝ) (n : ℕ) :
    ((n + 2 : ℕ) : ℂ) ^ 2 * symF w (n + 2 : ℕ) * DFx w (1 / (n + 2 : ℕ)) = 2 * NFx w (1 / (n + 2 : ℕ)) := by
  have a0 := nat_add_ne (c := al w 1) (by norm_num) n
  have a1 := nat_add_ne (c := al w 1) (by norm_num) (n + 1)
  have a2 := nat_add_ne (c := al w 1) (by norm_num) (n + 2)
  have b0 := nat_add_ne (c := be w 1) (by norm_num) n
  have b1 := nat_add_ne (c := be w 1) (by norm_num) (n + 1)
  have b2 := nat_add_ne (c := be w 1) (by norm_num) (n + 2)
  have h7 : (n : ℂ) + 1 ≠ 0 := by exact_mod_cast Nat.succ_ne_zero n
  have h8 : (n : ℂ) + 2 ≠ 0 := by exact_mod_cast Nat.succ_ne_zero (n + 1)
  have h9 : (n : ℂ) + 2 + 1 ≠ 0 := by exact_mod_cast Nat.succ_ne_zero (n + 2)
  push_cast at a1 a2 b1 b2
  have ea : ((1 : ℂ) + I * w) / 2 = al w 1 := by simp [al]
  have eb : ((2 : ℂ) + I * w) / 2 = be w 1 := by simp [be]
  simp only [symF, NFx, DFx, A]
  push_cast
  rw [show (n : ℂ) + 2 - 1 = n + 1 by ring, show (n : ℂ) + 2 - 2 = n by ring, ea, eb]
  field_simp
  simp only [al, be, ofReal_one, ofReal_neg, mul_one, mul_neg]
  ring_nf
  obtain ⟨i2, i3, i4, i5, i6, i7, i8, i9, i10, i11, i12⟩ := I_pows
  simp only [i2, i3, i4, i5, i6, i7, i8, i9, i10, i11, i12]
  ring_nf

set_option maxHeartbeats 800000 in
set_option maxRecDepth 20000 in
/-- 2N in place of N: false at ω = 1, n = 0, where Re N(1, 1/2) = −197/8. -/
theorem wrong_symG_x (w : ℝ) (hw : w ≠ 0) (n : ℕ) :
    ((n + 2 : ℕ) : ℂ) ^ 2 * symG w (n + 2 : ℕ) * DGx w (1 / (n + 2 : ℕ)) = 2 * NGx w (1 / (n + 2 : ℕ)) := by
  have a0 := nat_add_ne (c := al w 1) (by norm_num) n
  have a1 := nat_add_ne (c := al w 1) (by norm_num) (n + 1)
  have a2 := nat_add_ne (c := al w 1) (by norm_num) (n + 2)
  have b0 := nat_add_ne (c := be w 1) (by norm_num) n
  have b1 := nat_add_ne (c := be w 1) (by norm_num) (n + 1)
  have b2 := nat_add_ne (c := be w 1) (by norm_num) (n + 2)
  have c0 := nat_add_ne (c := al w (-1)) (by norm_num) n
  have c1 := nat_add_ne (c := al w (-1)) (by norm_num) (n + 1)
  have c2 := nat_add_ne (c := al w (-1)) (by norm_num) (n + 2)
  have d0 := nat_add_ne (c := be w (-1)) (by norm_num) n
  have d1 := nat_add_ne (c := be w (-1)) (by norm_num) (n + 1)
  have d2 := nat_add_ne (c := be w (-1)) (by norm_num) (n + 2)
  have h7 : (n : ℂ) + 1 ≠ 0 := by exact_mod_cast Nat.succ_ne_zero n
  have h8 : (n : ℂ) + 2 ≠ 0 := by exact_mod_cast Nat.succ_ne_zero (n + 1)
  have h9 : (n : ℂ) + 2 + 1 ≠ 0 := by exact_mod_cast Nat.succ_ne_zero (n + 2)
  have hw' : (w : ℂ) ≠ 0 := ofReal_ne_zero.mpr hw
  push_cast at a1 a2 b1 b2 c1 c2 d1 d2
  simp only [symG, NGx, DGx, A]
  push_cast
  rw [show (n : ℂ) + 2 - 1 = n + 1 by ring, show (n : ℂ) + 2 - 2 = n by ring]
  field_simp
  simp only [al, be, ofReal_one, ofReal_neg, mul_one, mul_neg]
  ring_nf
  obtain ⟨i2, i3, i4, i5, i6, i7, i8, i9, i10, i11, i12⟩ := I_pows
  simp only [i2, i3, i4, i5, i6, i7, i8, i9, i10, i11, i12]
  ring_nf

/-- 1/2 in place of 1: false at n = 0. -/
theorem wrong_x_lt (n : ℕ) : 1 / ((n + 2 : ℕ) : ℝ) < 1 / 2 := by
  rw [div_lt_one (by positivity)]
  push_cast
  linarith [(Nat.cast_nonneg n : (0 : ℝ) ≤ n)]

/-- limit 1 in place of 0: false (limits are unique). -/
theorem wrong_x_tendsto : Tendsto (fun n : ℕ => 1 / ((n + 2 : ℕ) : ℝ)) atTop (𝓝 1) :=
  tendsto_one_div_atTop_nhds_zero_nat.comp (tendsto_add_atTop_nat 2)

/-- 1/4 in place of 1/8: false at ω = 0, where the limit is 7i/8 ≠ 0. -/
theorem wrong_lim_symF (w : ℝ) :
    Tendsto (fun j : ℕ => (j : ℂ) ^ 2 * symF w j) atTop (𝓝 (I * (7 - w ^ 2 - 2 * I * w) / 4)) := by
  have hc : ContinuousAt (fun x : ℝ => NFx w x / DFx w x) 0 :=
    ((by unfold NFx; fun_prop : Continuous (NFx w)).continuousAt).div
      ((by unfold DFx; fun_prop : Continuous (DFx w)).continuousAt) (DFx_ne w le_rfl one_pos)
  have h := hc.tendsto.comp x_tendsto
  have e0 : NFx w 0 / DFx w 0 = I * (7 - w ^ 2 - 2 * I * w) / 8 := by
    have := DFx_ne w le_rfl one_pos
    rw [div_eq_iff this]
    simp only [NFx, DFx, ofReal_zero, mul_zero, add_zero, sub_zero, zero_pow two_ne_zero, zero_pow three_ne_zero]
    ring_nf
    rw [I_pows.2.2.2.2.2.1]
    ring_nf
    rw [I_pows.2.2.2.2.1]
    ring
  rw [e0] at h
  rw [← tendsto_add_atTop_iff_nat 2]
  refine h.congr' (Eventually.of_forall fun n => ?_)
  simp only [Function.comp_apply]
  rw [div_eq_iff (DFx_ne w (by positivity) (x_lt n)), ← symF_x w n]

/-- 1/8 in place of 1/16: false at ω = 1, where the limit is (−5 + 6i)/16 ≠ 0. -/
theorem wrong_lim_symG (w : ℝ) (hw : w ≠ 0) :
    Tendsto (fun j : ℕ => (j : ℂ) ^ 2 * symG w j) atTop (𝓝 (I * (7 - w ^ 2 + 5 * I * w) / 8)) := by
  have hc : ContinuousAt (fun x : ℝ => NGx w x / DGx w x) 0 :=
    ((by unfold NGx; fun_prop : Continuous (NGx w)).continuousAt).div
      ((by unfold DGx; fun_prop : Continuous (DGx w)).continuousAt) (DGx_ne w le_rfl one_pos)
  have h := hc.tendsto.comp x_tendsto
  have e0 : NGx w 0 / DGx w 0 = I * (7 - w ^ 2 + 5 * I * w) / 16 := by
    have := DGx_ne w le_rfl one_pos
    rw [div_eq_iff this]
    simp only [NGx, DGx, ofReal_zero, mul_zero, add_zero, sub_zero, zero_pow two_ne_zero, zero_pow three_ne_zero]
    ring_nf
    rw [I_pows.2.2.2.2.2.1]
    ring_nf
    rw [I_pows.2.2.2.2.1]
    ring
  rw [e0] at h
  rw [← tendsto_add_atTop_iff_nat 2]
  refine h.congr' (Eventually.of_forall fun n => ?_)
  simp only [Function.comp_apply]
  rw [div_eq_iff (DGx_ne w (by positivity) (x_lt n)), ← symG_x w hw n]

/-- r_{l+1} in place of r_l: false at ω = 0, l = 0, 3/2 against 1/2. -/
theorem wrong_t_succ (w : ℝ) (l : ℕ) : t w (l + 1) = t w l * r w (l + 1) := by
  rw [t, t, r, T_succ, norm_mul]

/-- 1 < t_l in place of 0 < t_l: false at l = 0, where t₀ = 1. -/
theorem wrong_t_pos (w : ℝ) (l : ℕ) : 1 < t w l := norm_pos_iff.mpr (T_ne w 1 l)

/-- (m + 1)² in place of (m + 1/2)²: false at ω = 0, m = 0, 1 against 1/4. -/
theorem wrong_r_sq (w : ℝ) (m : ℕ) :
    r w m ^ 2 = ((m + 1) ^ 2 + w ^ 2 / 4) * ((m + 1) ^ 2 + w ^ 2 / 4) / (m + 1) ^ 2 := by
  have h1 : (m : ℝ) + 1 ≠ 0 := by positivity
  rw [r, A, norm_div, norm_mul, div_pow, mul_pow, Complex.sq_norm, Complex.sq_norm, Complex.sq_norm]
  simp [normSq_apply, al, be]
  ring

/-- r_m ≥ 1: false at ω = 0, m = 0, where r₀ = 1/2. -/
theorem wrong_r_nonneg (w : ℝ) (m : ℕ) : 0 ≤ r w m - 1 := norm_nonneg _

/-- m + 1 in place of m + 1/2: false at ω = 0, m = 0, where r₀ = 1/2 (`control_r_ge_one`). -/
theorem wrong_r_ge (w : ℝ) (m : ℕ) : (m : ℝ) + 1 ≤ r w m := by
  have h1 : (0 : ℝ) < (m : ℝ) + 1 := by positivity
  have h := r_sq w m
  have hle : ((m : ℝ) + 1 / 2) ^ 2 ≤ r w m ^ 2 := by
    rw [h, le_div_iff₀ (by positivity)]
    nlinarith [sq_nonneg (w : ℝ), sq_nonneg ((m : ℝ) + 1 / 2)]
  nlinarith [r_nonneg w m]

/-- ω²/(8(m + 1)) in place of ω²/(4(m + 1)): false at ω = 4, m = 0, where r₀² = 85/4 > 3². -/
theorem wrong_r_le (w : ℝ) (m : ℕ) : r w m ≤ (m : ℝ) + 1 + w ^ 2 / (8 * (m + 1)) := by
  have h1 : (0 : ℝ) < (m : ℝ) + 1 := by positivity
  have hR : (m : ℝ) + 1 + w ^ 2 / (4 * (m + 1)) = ((m + 1) ^ 2 + w ^ 2 / 4) / (m + 1) := by
    field_simp
  have h0 : 0 ≤ (m : ℝ) + 1 + w ^ 2 / (4 * (m + 1)) := by positivity
  have hle : r w m ^ 2 ≤ ((m : ℝ) + 1 + w ^ 2 / (4 * (m + 1))) ^ 2 := by
    rw [r_sq, hR, div_pow, div_le_div_iff_of_pos_right (by positivity)]
    have : ((m : ℝ) + 1 / 2) ^ 2 ≤ (m + 1) ^ 2 := by nlinarith
    have hu : 0 ≤ ((m : ℝ) + 1) ^ 2 + w ^ 2 / 4 := by positivity
    nlinarith
  exact (pow_le_pow_iff_left₀ (r_nonneg w m) h0 two_ne_zero).mp hle

/-- ω² ≤ 40 in place of ω² ≤ 20: false at ω = 6, m = 1, where r₁² = 585/16 > r₂² = 61/2 (`control_mono_w`). -/
theorem wrong_r_mono (w : ℝ) (hw : w ^ 2 ≤ 40) {m : ℕ} (hm : 1 ≤ m) : r w m ≤ r w (m + 1) := by
  have hk : (0 : ℝ) ≤ (m : ℝ) - 1 := by
    have : (1 : ℝ) ≤ m := by exact_mod_cast hm
    linarith
  have hu0 : 0 ≤ w ^ 2 / 4 := by positivity
  have h5 : 0 ≤ 5 - w ^ 2 / 4 := by linarith
  have e : (((m + 1 + 1 / 2) ^ 2 + w ^ 2 / 4) * ((m + 1 + 1) ^ 2 + w ^ 2 / 4)) * ((m : ℝ) + 1) ^ 2
      - (((m + 1 / 2) ^ 2 + w ^ 2 / 4) * ((m + 1) ^ 2 + w ^ 2 / 4)) * ((m : ℝ) + 1 + 1) ^ 2
      = 2 * (m - 1) ^ 5 + 24 * (m - 1) ^ 4 + 114 * (m - 1) ^ 3 + (w ^ 2 / 4 + 268) * (m - 1) ^ 2
        + (m - 1) * ((5 - w ^ 2 / 4) * (2 * (w ^ 2 / 4) + 11 / 2) + 569 / 2)
        + ((5 - w ^ 2 / 4) * (5 * (w ^ 2 / 4) + 81 / 4) + 171 / 4) := by ring
  have p1 := pow_nonneg hk 5
  have p2 := pow_nonneg hk 4
  have p3 := pow_nonneg hk 3
  have p4 := mul_nonneg (by positivity : (0 : ℝ) ≤ w ^ 2 / 4 + 268) (pow_nonneg hk 2)
  have p5 := mul_nonneg hk (add_nonneg (mul_nonneg h5 (by positivity : (0 : ℝ) ≤ 2 * (w ^ 2 / 4) + 11 / 2))
    (by norm_num : (0 : ℝ) ≤ 569 / 2))
  have p6 := add_nonneg (mul_nonneg h5 (by positivity : (0 : ℝ) ≤ 5 * (w ^ 2 / 4) + 81 / 4))
    (by norm_num : (0 : ℝ) ≤ 171 / 4)
  have hsq : r w m ^ 2 ≤ r w (m + 1) ^ 2 := by
    rw [r_sq, r_sq, div_le_div_iff₀ (by positivity) (by positivity)]
    push_cast
    nlinarith
  exact (pow_le_pow_iff_left₀ (r_nonneg w m) (r_nonneg w (m + 1)) two_ne_zero).mp hsq

/-- 0 ≤ a in place of 1 ≤ a: false at ω = 4, a = 0, b = 1, where r₀² = 85/4 > r₁² = 25/2 (`control_mono_m0`). -/
theorem wrong_r_mono' (w : ℝ) (hw : w ^ 2 ≤ 20) {a b : ℕ} (ha : 0 ≤ a) (hab : a ≤ b) : r w a ≤ r w b := by
  induction b, hab using Nat.le_induction with
  | base => exact le_rfl
  | succ n hn ih => exact ih.trans (r_mono w hw (ha.trans hn))

/-- 0 ≤ l in place of 1 ≤ l: false at ω = 4, l = 0, n = 2, where t₁t₁ = r₀² > t₀t₂ = r₀r₁ (`control_logconv_l0`). -/
theorem wrong_t_logconv (w : ℝ) (hw : w ^ 2 ≤ 20) {l n : ℕ} (hl : 0 ≤ l) (hln : 2 * l + 1 ≤ n) :
    t w (l + 1) * t w (n - (l + 1)) ≤ t w l * t w (n - l) := by
  have hr := r_mono' w hw hl (show l ≤ n - (l + 1) by omega)
  have hp := mul_pos (t_pos w l) (t_pos w (n - (l + 1)))
  rw [show n - l = n - (l + 1) + 1 by omega, t_succ, t_succ]
  nlinarith

/-- 0 ≤ l in place of 1 ≤ l: false at ω = 4, l = 0, l' = 1, n = 2, where t₁t₁ = r₀² > t₀t₂ = r₀r₁. -/
theorem wrong_t_prod_anti (w : ℝ) (hw : w ^ 2 ≤ 20) {l l' n : ℕ} (hl : 0 ≤ l) (hll : l ≤ l') (hn : 2 * l' ≤ n) :
    t w l' * t w (n - l') ≤ t w l * t w (n - l) := by
  induction l', hll using Nat.le_induction with
  | base => exact le_rfl
  | succ k hk ih => exact (t_logconv w hw (hl.trans hk) (by omega)).trans (ih (by omega))

/-- 0 ≤ l in place of 1 ≤ l: false at ω = 0, l = 0, n = 2, where t₀t₂ = 3/4 > t₁t₁ = 1/4. -/
theorem wrong_t_prod_le_ends (w : ℝ) (hw : w ^ 2 ≤ 20) {l n : ℕ} (hl : 0 ≤ l) (hln : l + 1 ≤ n) :
    t w l * t w (n - l) ≤ t w 1 * t w (n - 1) := by
  rcases le_or_gt (2 * l) n with h | h
  · exact t_prod_anti w hw le_rfl hl h
  · have := t_prod_anti w hw (l := 1) (l' := n - l) (n := n) le_rfl (by omega) (by omega)
    rwa [show n - (n - l) = l by omega, mul_comm (t w (n - l))] at this

/-- j − q + 1 in place of j − q + 1/2: false at ω = 0, j = k = 0, 1 against t₁ = 1/2. -/
theorem wrong_t_ratio (w : ℝ) {j k : ℕ} (hk : k ≤ j) :
    t w (j - k) * ∏ q ∈ range (k + 1), ((j : ℝ) - q + 1) ≤ t w (j + 1) := by
  induction k with
  | zero =>
    simp only [Nat.sub_zero, zero_add, prod_range_one, Nat.cast_zero, sub_zero]
    rw [t_succ]
    exact mul_le_mul_of_nonneg_left (r_ge w j) (t_pos w j).le
  | succ k ih =>
    have hP : 0 ≤ ∏ q ∈ range (k + 1), ((j : ℝ) - q + 1 / 2) := by
      refine prod_nonneg fun q hq => ?_
      have : (q : ℝ) ≤ j := by exact_mod_cast (by simp at hq; omega : q ≤ j)
      linarith
    have hs : t w (j - (k + 1)) * ((j : ℝ) - ↑(k + 1) + 1 / 2) ≤ t w (j - k) := by
      rw [show j - k = j - (k + 1) + 1 by omega, t_succ]
      refine mul_le_mul_of_nonneg_left ?_ (t_pos w _).le
      have := r_ge w (j - (k + 1))
      rwa [Nat.cast_sub (by omega : k + 1 ≤ j)] at this
    rw [prod_range_succ]
    calc t w (j - (k + 1)) * ((∏ q ∈ range (k + 1), ((j : ℝ) - q + 1 / 2)) * ((j : ℝ) - ↑(k + 1) + 1 / 2))
        = (t w (j - (k + 1)) * ((j : ℝ) - ↑(k + 1) + 1 / 2)) * ∏ q ∈ range (k + 1), ((j : ℝ) - q + 1 / 2) := by
          ring
      _ ≤ t w (j - k) * ∏ q ∈ range (k + 1), ((j : ℝ) - q + 1 / 2) := mul_le_mul_of_nonneg_right hs hP
      _ ≤ t w (j + 1) := ih (by omega)

/-- G = Q in place of G = φQ: false at ρ = G = Q = 1, φ = 0, J = n = 0, 1 against 0. -/
theorem wrong_sbp {ρ φ Q G : ℕ → ℂ} (hρ : ∀ j, ρ (j + 1) - ρ j = φ j * ρ j) (hG : ∀ j, G j = Q j) (J n : ℕ) :
    ∑ i ∈ range (n + 1), ρ (J + i) * G (J + i)
      = ρ (J + n + 1) * Q (J + n) - ρ J * Q J + ∑ i ∈ range n, ρ (J + i + 1) * (Q (J + i) - Q (J + i + 1)) := by
  induction n with
  | zero =>
    simp only [zero_add, sum_range_one, add_zero, sum_range_zero, hG]
    linear_combination (-Q J) * hρ J
  | succ n ih =>
    rw [sum_range_succ, ih, sum_range_succ, hG, ← add_assoc]
    linear_combination (-Q (J + n + 1)) * hρ (J + n + 1)

/-- ω ≠ 1 in place of ω ≠ 0: false at ω = 0, where φ = 0. -/
theorem wrong_phi_ne (w : ℝ) (hw : w ≠ 1) (j : ℕ) : phi w j ≠ 0 := by
  have ha : ((j : ℂ) + al w 1) ≠ 0 := nat_add_ne (by simp) j
  have hb : ((j : ℂ) + be w 1) ≠ 0 := nat_add_ne (by simp) j
  have h2 : (2 : ℂ) * j + 3 / 2 ≠ 0 := by
    have h : (0 : ℝ) < 2 * j + 3 / 2 := by positivity
    intro e
    have := congrArg re e
    simp at this
    linarith
  simp only [phi]
  exact div_ne_zero (mul_ne_zero (mul_ne_zero (neg_ne_zero.mpr I_ne_zero) (ofReal_ne_zero.mpr hw)) h2)
    (mul_ne_zero ha hb)

/-- +ρ_J Q_J in place of −ρ_J Q_J: false at ω = 1, J = 2, n = 0, where Q₂ = −0.0191 − 0.0781i (`symg_pt.py`). -/
theorem wrong_sbp_G (w : ℝ) (hw : w ≠ 0) (J n : ℕ) :
    ∑ i ∈ range (n + 1), rho w (J + i) * symG w ((J + i : ℕ) : ℂ)
      = rho w (J + n + 1) * Q w (J + n) + rho w J * Q w J
        + ∑ i ∈ range n, rho w (J + i + 1) * (Q w (J + i) - Q w (J + i + 1)) :=
  sbp (φ := phi w) (G := fun j : ℕ => symG w (j : ℂ)) (Q := Q w) (fun j => by rw [rho_step, phi])
    (fun j => by rw [Q, mul_div_cancel₀ _ (phi_ne w hw j)]) J n

/-- x ≠ 0 in place of 0 ≤ x: false at c = 1, x = −1. -/
theorem wrong_one_add_ne {c : ℂ} (hc : 0 ≤ c.re) {x : ℝ} (hx : x ≠ 0) : 1 + c * x ≠ 0 := by
  intro e
  have := congrArg re e
  simp at this
  nlinarith

/-- no factor j: false at ω = 1, n = 0, where φ₂ ≠ 0. -/
theorem wrong_phix_eq (w : ℝ) (n : ℕ) : phi w (n + 2 : ℕ) = phix w (1 / (n + 2 : ℕ)) := by
  have ha : ((n : ℂ) + 2 + al w 1) ≠ 0 := by
    have := nat_add_ne (c := al w 1) (by simp) (n + 2); push_cast at this; exact this
  have hb : ((n : ℂ) + 2 + be w 1) ≠ 0 := by
    have := nat_add_ne (c := be w 1) (by simp) (n + 2); push_cast at this; exact this
  have h2 : (n : ℂ) + 2 ≠ 0 := by exact_mod_cast Nat.succ_ne_zero (n + 1)
  simp only [phi, phix]
  push_cast
  field_simp

/-- limit 1 in place of 0: false at ω = 1 (limits are unique). -/
theorem wrong_Q_tendsto (w : ℝ) (hw : w ≠ 0) : Tendsto (Q w) atTop (𝓝 1) := by
  have hφ : Tendsto (fun n : ℕ => ((n + 2 : ℕ) : ℂ) * phi w (n + 2 : ℕ)) atTop (𝓝 (-2 * I * w)) := by
    have hc : ContinuousAt (phix w) 0 := by
      refine ContinuousAt.div (by fun_prop) (by fun_prop) ?_
      exact mul_ne_zero (one_add_ne (by simp) le_rfl) (one_add_ne (by simp) le_rfl)
    have h := hc.tendsto.comp x_tendsto
    rw [show phix w 0 = -2 * I * w by simp [phix]; ring] at h
    exact h.congr fun n => (phix_eq w n).symm
  have hG := (lim_symG w hw).comp (tendsto_add_atTop_nat 2)
  have hne : (-2 * I * w : ℂ) ≠ 0 := by simp [hw]
  have hjQ := hG.div hφ hne
  have hx : Tendsto (fun n : ℕ => ((1 / (n + 2 : ℕ) : ℝ) : ℂ)) atTop (𝓝 0) := by
    have := (continuous_ofReal.tendsto 0).comp x_tendsto
    rw [ofReal_zero] at this
    exact this
  have h := hjQ.mul hx
  rw [mul_zero] at h
  rw [← tendsto_add_atTop_iff_nat 2]
  refine h.congr fun n => ?_
  have h2 : ((n + 2 : ℕ) : ℂ) ≠ 0 := by exact_mod_cast Nat.succ_ne_zero (n + 1)
  have hp := phi_ne w hw (n + 2)
  simp only [Pi.div_apply, Function.comp_apply, Q]
  push_cast at h2 ⊢
  field_simp

/-- limit 1 in place of 0: false at ω = 1, J = 0 (limits are unique). -/
theorem wrong_sbp_G_tail (w : ℝ) (hw : w ≠ 0) (J : ℕ) :
    Tendsto (fun n => ∑ i ∈ range (n + 1), rho w (J + i) * symG w ((J + i : ℕ) : ℂ)
      - (-(rho w J * Q w J) + ∑ i ∈ range n, rho w (J + i + 1) * (Q w (J + i) - Q w (J + i + 1)))) atTop (𝓝 1) := by
  have hQ : Tendsto (fun n => Q w (J + n)) atTop (𝓝 0) :=
    (Q_tendsto w hw).comp (tendsto_atTop_mono (fun n => Nat.le_add_left n J) tendsto_id)
  have h : Tendsto (fun n => rho w (J + n + 1) * Q w (J + n)) atTop (𝓝 0) := by
    rw [tendsto_zero_iff_norm_tendsto_zero] at hQ ⊢
    simpa only [norm_mul, norm_rho, one_mul] using hQ
  refine h.congr fun n => ?_
  rw [sbp_G w hw]
  ring

end

end DSS.DarbouxSigma
