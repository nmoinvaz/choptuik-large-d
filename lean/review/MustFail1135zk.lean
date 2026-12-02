import DSS

/-!
#1135: 41 mutated statements under the proof scripts of the true ones in `DSS/Route3SupG.lean`, `DSS/Route3SupCtl.lean`
and `DSS/Route3SupMinus.lean` other than its rows (route 3's hC, §10.2's sups for μ = ν − 2 and their lemmas, FORMAL.md
row 21; the controls are not copied). This file must NOT compile. From `lean/`:

    lake env lean review/MustFail1135zk.lean      -- exit 1, with 42 errors (a script can fail at several steps)

It shows that those proof scripts do not close a false goal. Each mutated statement is false at the point its
docstring names. Made by the scratch script `mkmustfail1135zk.py`, which copies each true theorem and changes only
its statement.
-/

namespace DSS.Route3SupG

open Complex Finset DSS.Route3 DSS.Route3Split DSS.Route3Interior DSS.Route3Sup
open DSS.Route3Cancel (near far single r0 r1 r2 T1 Inputs A al be facts A_sub1 A_sub2)

noncomputable section

/-- the rows a < n only: false at `famZ1` with n = 28 and ω ∈ [3.8221, 3.8222], whose rows 0..27 pass and row 28 fails
(check_d.py, part 3). -/
theorem wrong_cover_of_rows (f : Fam) {n : ℕ} {w0 w1 : ℚ} (h : ∀ a < n, rowOk f n w0 w1 a = true) :
    f.cover n w0 w1 = true := by
  simp only [Fam.cover, List.all_eq_true, List.mem_range]
  intro a ha
  have := h a ha
  simpa only [rowOk, List.all_eq_true, List.mem_range] using this

/-- twice the product d_p d_q d_r: false at w = 0, ν = 1, λ_p = λ_q = λ_r = 0, d = 1, j = 3, where NP ≠ 0 (check_d.py,
part 4). -/
theorem wrong_near_mul (w nu lp lq lr : ℝ) (dp dq dr : ℂ) {j : ℝ} (hj : 2 < j) :
    near w nu lp lq lr dp dq dr j * Pr w nu lr j
      = NP j (be w nu) (al w lr) (be w lr) (2 * (dp * dq * dr)) (T1 w lq + T1 w lp) := by
  obtain ⟨e0, e1, e2, e3, e4, e5, e6, e7, e8⟩ := facts w nu lr hj
  have k1 : 2 * (j : ℂ) - 1 + I * lr * w = 2 * ((j : ℂ) + (al w lr - 1)) := by simp only [al]; ring
  have k2 : 2 * (j : ℂ) + 2 + I * nu * w = 2 * ((j : ℂ) + be w nu) := by simp only [be]; ring
  have k3 : 2 * (j : ℂ) - 3 + I * lr * w = 2 * ((j : ℂ) + (al w lr - 2)) := by simp only [al]; ring
  simp only [near, r0, r1, r2, Route3Cancel.cj, A_sub1, A_sub2]
  simp only [A, k1, k2, k3, Pr, NP]
  clear k1 k2 k3
  generalize T1 w lq + T1 w lp = t
  generalize al w nu = a at e3 ⊢
  generalize be w nu = b at e4 ⊢
  generalize al w lr = c at e5 e7 ⊢
  generalize be w lr = d at e6 e8 ⊢
  field_simp
  ring

/-- /4 in place of /8: false at w = 0, ν = 1, λ_r = 0, d = 1, j = 3 (check_d.py, part 4). -/
theorem wrong_far_mul (w nu lr : ℝ) (dp dq dr : ℂ) {j : ℝ} (hj : 2 < j) :
    far w nu dp dq dr j * Pr w nu lr j
      = -(dp * dq * dr) / 4 * (((j : ℂ) + (al w lr - 1)) * ((j : ℂ) + (be w lr - 1)) * ((j : ℂ) + (be w lr - 2))) := by
  obtain ⟨e0, e1, e2, e3, e4, -⟩ := facts w nu lr hj
  simp only [far, r0, A, Pr]
  generalize al w nu = a at e3 ⊢
  generalize be w nu = b at e4 ⊢
  field_simp

/-- /4 in place of /2: false at w = 1, ν = 1, λ_r = 0, F₂ = d_r = 1, j = 3 (check_d.py, part 4). -/
theorem wrong_single_mul (w nu lr : ℝ) (F2 dr : ℂ) {j : ℝ} (hj : 2 < j) (hl : nu - lr ≠ 0) (hw : w ≠ 0) :
    single w nu lr 1 1 F2 dr j * Pr w nu lr j
      = F2 * dr / 4 * ((2 * (j : ℂ) + al w nu + be w lr)
        * (((j : ℂ) + (al w lr - 1)) * ((j : ℂ) + (be w lr - 1)) * ((j : ℂ) + (be w lr - 2)))) := by
  obtain ⟨e0, e1, e2, e3, e4, -⟩ := facts w nu lr hj
  have hc : al w lr = al w nu + I * (lr - nu) * w / 2 := by simp only [al]; ring
  have hd : be w lr = be w nu + I * (lr - nu) * w / 2 := by simp only [be]; ring
  have hl' : (nu : ℂ) - lr ≠ 0 := by exact_mod_cast hl
  have hw' : (w : ℂ) ≠ 0 := by exact_mod_cast hw
  simp only [single, hl, ↓reduceIte, A, Pr]
  rw [hc, hd]
  generalize al w nu = a at e3 ⊢
  generalize be w nu = b at e4 ⊢
  field_simp
  ring

/-- /512 in place of /1024: false at w = 0, ν = λ = 0, j = 3, where PF > 0 (check_d.py, part 4). -/
theorem wrong_sq_norm_Pr (w nu lr j : ℝ) : ‖Pr w nu lr (j : ℂ)‖ ^ 2 = PF w nu lr j / 512 := by
  have e : Pr w nu lr j = ((1 / 32 : ℝ) : ℂ) * ((((2 * j + 1 : ℝ) : ℂ) + ((nu * w : ℝ) : ℂ) * I)
      * (((2 * j + 2 : ℝ) : ℂ) + ((nu * w : ℝ) : ℂ) * I) * (((2 * j - 1 : ℝ) : ℂ) + ((lr * w : ℝ) : ℂ) * I)
      * (((2 * j : ℝ) : ℂ) + ((lr * w : ℝ) : ℂ) * I) * (((2 * j - 2 : ℝ) : ℂ) + ((lr * w : ℝ) : ℂ) * I)) := by
    simp only [Pr, al, be]
    push_cast
    ring
  rw [e, norm_mul, norm_mul, norm_mul, norm_mul, norm_mul, mul_pow, mul_pow, mul_pow, mul_pow, mul_pow,
    Complex.norm_real, Real.norm_eq_abs, sq_abs]
  simp only [Complex.sq_norm, normSq_add_mul_I, PF]
  ring

/-- 0 < j in place of 2 < j: false at j = 1, w = 0 (check_d.py, part 4). -/
theorem wrong_PF_pos (w nu lr : ℝ) {j : ℝ} (hj : 0 < j) : 0 < PF w nu lr j := by
  have h1 : (0 : ℝ) < 2 * j - 2 := by linarith
  have h2 : (0 : ℝ) < 2 * j - 1 := by linarith
  have h3 : (0 : ℝ) < 2 * j := by linarith
  have h4 : (0 : ℝ) < 2 * j + 1 := by linarith
  have h5 : (0 : ℝ) < 2 * j + 2 := by linarith
  simp only [PF]
  positivity

/-- K₀ in place of K₀²: false at K₀ = 2, C = Q = 1, p = 2, P_R = 1, P_I = 0 (check_d.py, part 4). -/
theorem wrong_norm_id {C Q : ℂ} {K0 p PR PI : ℝ} (h : (K0 : ℂ) * (C * Q) = p * (PR + I * PI)) :
    K0 * (‖C‖ ^ 2 * ‖Q‖ ^ 2) = p ^ 2 * (PR ^ 2 + PI ^ 2) := by
  have e : ‖(PR : ℂ) + PI * I‖ ^ 2 = PR ^ 2 + PI ^ 2 := by rw [Complex.sq_norm, normSq_add_mul_I]
  rw [mul_comm I] at h
  have h2 := congrArg (fun z => ‖z‖ ^ 2) h
  simp only [norm_mul, mul_pow, Complex.norm_real, Real.norm_eq_abs, sq_abs] at h2
  rw [e] at h2
  exact h2

/-- S·p in place of S|p|: false at C = 0, p = −1, ν = j = c₀ = S = E = 1, N = 0, d = 1 (check_d.py, part 4). -/
theorem wrong_bound_of {C : ℂ} {p nu j c0 S E N : ℝ} (d : ℕ) (hj : 0 < j) (hE : 0 < E) (hc0 : 0 < c0) (hS : 0 ≤ S)
    (hnu : 0 ≤ nu) (hid : ‖C‖ ^ 2 * (c0 * j ^ 4 * E) = p ^ 2 * nu ^ (2 * d) * N) (hN : N ≤ c0 * S ^ 2 * E) :
    ‖C‖ ≤ S * p * nu ^ d / j ^ 2 := by
  rw [← sq_le_sq₀ (norm_nonneg _) (by positivity)]
  have hpos : 0 < c0 * j ^ 4 * E := by positivity
  refine le_of_mul_le_mul_right ?_ hpos
  rw [hid]
  calc p ^ 2 * nu ^ (2 * d) * N ≤ p ^ 2 * nu ^ (2 * d) * (c0 * S ^ 2 * E) := by gcongr
    _ = (S * |p| * nu ^ d / j ^ 2) ^ 2 * (c0 * j ^ 4 * E) := by
      have hj4 : j ^ 4 ≠ 0 := by positivity
      rw [div_pow, mul_pow, mul_pow, sq_abs, ← pow_mul, div_mul_eq_mul_div, eq_div_iff (by positivity)]
      ring

end

end DSS.Route3SupG

namespace DSS.Route3SupCtl

open Complex DSS.Route3 DSS.Route3Split DSS.Route3Interior DSS.Route3Sup DSS.Route3SupG
open DSS.Route3SupMinus DSS.Route3SupZero DSS.Route3SupPlus

/-- `true` in the conclusion: false at `famP2`, n = 12, a = 12, whose row 12 fails (check_d.py, part 3). -/
theorem wrong_cover_false_of_row (f : Fam) {n : ℕ} {w0 w1 : ℚ} {a : ℕ} (ha : a < n + 1)
    (h : rowOk f n w0 w1 a = false) : f.cover n w0 w1 = true := by
  rw [Bool.eq_false_iff] at h ⊢
  intro hc
  apply h
  simp only [Fam.cover, List.all_eq_true, List.mem_range] at hc
  simpa only [rowOk, List.all_eq_true, List.mem_range] using hc a ha

/-- `false` in place of `true`: false, the point box is bad with S′ = 47 / 100 (check_d.py, part 3). -/
theorem wrong_box_m2_bad : famM2c.bad box_m2 = false := by decide +kernel

/-- `false` in place of `true`: false, the point box is bad with S′ = 9 / 10 (check_d.py, part 3). -/
theorem wrong_box_m0_bad : famM0c.bad box_m0 = false := by decide +kernel

/-- `false` in place of `true`: false, the point box is bad with S′ = 101 / 100 (check_d.py, part 3). -/
theorem wrong_box_z1_bad : famZ1c.bad box_z1 = false := by decide +kernel

/-- `false` in place of `true`: false, the point box is bad with S′ = 91 / 100 (check_d.py, part 3). -/
theorem wrong_box_z0_bad : famZ0c.bad box_z0 = false := by decide +kernel

/-- `false` in place of `true`: false, the point box is bad with S′ = 104 / 100 (check_d.py, part 3). -/
theorem wrong_box_p2_bad : famP2c.bad box_p2 = false := by decide +kernel

/-- `false` in place of `true`: false, the point box is bad with S′ = 257 / 100 (check_d.py, part 3). -/
theorem wrong_box_p1_bad : famP1c.bad box_p1 = false := by decide +kernel

end DSS.Route3SupCtl

namespace DSS.Route3SupMinus

open Complex Finset DSS.Route3 DSS.Route3Split DSS.Route3Interior DSS.Route3Sup DSS.Route3SupG
open DSS.Route3Cancel (near far single r0 r1 r2 T1 Inputs A al be facts A_sub1 A_sub2)

noncomputable section

/-- 25 × 25 boxes in place of 29 × 29: false, the row 23 of that grid fails `Fam.ok` (check_d.py, part 3). -/
theorem wrong_famM2_cover : famM2.cover 24 (38221 / 10000) (38222 / 10000) = true :=
  cover_of_rows famM2 fun a ha => by
    interval_cases a
    exacts [famM2_row0, famM2_row1, famM2_row2, famM2_row3, famM2_row4, famM2_row5, famM2_row6, famM2_row7, famM2_row8,
      famM2_row9, famM2_row10, famM2_row11, famM2_row12, famM2_row13, famM2_row14, famM2_row15, famM2_row16,
      famM2_row17, famM2_row18, famM2_row19, famM2_row20, famM2_row21, famM2_row22, famM2_row23, famM2_row24,
      famM2_row25, famM2_row26, famM2_row27, famM2_row28]

/-- the sign of F₂ flipped: false at p = 1 (check_d.py, part 4). -/
theorem wrong_F2_m2 (nu : ℝ) (p : ℂ) : (M3 (nu - 2) p).F2 nu 2 = 1 / 4 := by
  simp only [Inputs.F2, M3, Fin.sum_univ_three, lab, amp, deg]
  simp
  norm_num

/-- the single term's F₂ negated: false at w = ω, ν = 3, J = 10, p = 1 (check_d.py, part 4). -/
theorem wrong_Cg_m2 (w nu : ℝ) (p J : ℂ) :
    Cg (M3 (nu - 2) p) w nu id 2 J = near w nu 1 1 (nu - 2) (-I) (-I) p J + far w nu (-I) p (-I) J
      + far w nu p (-I) (-I) J + single w nu (nu - 2) 1 1 (1 / 4) p J := by
  have hF := F2_m2 nu p
  simp only [Cg, Fin.sum_univ_three, adm_M3, trip_minus, hF]
  simp [M3, lab, amp]

/-- P_R − iP_I in place of P_R + iP_I: false at w = ω, ν = 3, j = 10, p = 1 (check_d.py, part 4). -/
theorem wrong_Cg_mul_m2 (w nu : ℝ) (p : ℂ) {j : ℝ} (hj : 2 < j) (hw : w ≠ 0) :
    ((128 : ℝ) : ℂ) * (Cg (M3 (nu - 2) p) w nu id 2 (j : ℂ) * Pr w nu (nu - 2) j)
      = p * (PRm2 (j : ℂ) nu w - I * PIm2 (j : ℂ) nu w) := by
  rw [Cg_m2]
  simp only [add_mul, near_mul _ _ _ _ _ _ _ _ hj, far_mul _ _ _ _ _ _ hj,
    single_mul w nu (nu - 2) _ _ hj (by intro h; linarith) hw]
  simp only [NP, T1, al, be, PRm2, PIm2]
  push_cast
  generalize (j : ℂ) = J
  generalize (nu : ℂ) = N
  generalize (w : ℂ) = W
  linear_combination (-32 * J ^ 4 * p - 8 * J ^ 3 * I ^ 2 * p * W ^ 2 - 48 * J ^ 3 * I * N * p * W
    + 56 * J ^ 3 * I * p * W + 8 * J ^ 3 * p * W ^ 2 - 32 * J ^ 3 * p - 4 * J ^ 2 * I ^ 3 * N * p * W ^ 3
    + 4 * J ^ 2 * I ^ 3 * p * W ^ 3 - 24 * J ^ 2 * I ^ 2 * N ^ 2 * p * W ^ 2 + 68 * J ^ 2 * I ^ 2 * N * p * W ^ 2
    - 52 * J ^ 2 * I ^ 2 * p * W ^ 2 + 4 * J ^ 2 * I * N * p * W ^ 3 - 48 * J ^ 2 * I * N * p * W
    - 4 * J ^ 2 * I * p * W ^ 3 + 112 * J ^ 2 * I * p * W - 24 * J ^ 2 * N ^ 2 * p * W ^ 2
    + 100 * J ^ 2 * N * p * W ^ 2 - 92 * J ^ 2 * p * W ^ 2 + 80 * J ^ 2 * p - 4 * J * I ^ 3 * N ^ 3 * p * W ^ 3
    + 20 * J * I ^ 3 * N ^ 2 * p * W ^ 3 - 32 * J * I ^ 3 * N * p * W ^ 3 + 20 * J * I ^ 3 * p * W ^ 3
    - 28 * J * I ^ 2 * N ^ 2 * p * W ^ 2 + 124 * J * I ^ 2 * N * p * W ^ 2 - 116 * J * I ^ 2 * p * W ^ 2
    - 12 * J * I * N ^ 3 * p * W ^ 3 + 64 * J * I * N ^ 2 * p * W ^ 3 - 112 * J * I * N * p * W ^ 3
    + 76 * J * I * N * p * W + 60 * J * I * p * W ^ 3 - 128 * J * I * p * W + 46 * J * N ^ 2 * p * W ^ 2
    - 172 * J * N * p * W ^ 2 + 140 * J * p * W ^ 2 - 16 * J * p - 6 * I ^ 3 * N ^ 3 * p * W ^ 3
    + 36 * I ^ 3 * N ^ 2 * p * W ^ 3 - 72 * I ^ 3 * N * p * W ^ 3 + 48 * I ^ 3 * p * W ^ 3
    - 2 * I ^ 2 * N ^ 4 * p * W ^ 4 + 14 * I ^ 2 * N ^ 3 * p * W ^ 4 - 36 * I ^ 2 * N ^ 2 * p * W ^ 4
    + 18 * I ^ 2 * N ^ 2 * p * W ^ 2 + 40 * I ^ 2 * N * p * W ^ 4 - 72 * I ^ 2 * N * p * W ^ 2
    - 16 * I ^ 2 * p * W ^ 4 + 72 * I ^ 2 * p * W ^ 2 + 9 * I * N ^ 3 * p * W ^ 3 - 48 * I * N ^ 2 * p * W ^ 3
    + 84 * I * N * p * W ^ 3 - 12 * I * N * p * W - 48 * I * p * W ^ 3 + 24 * I * p * W + 2 * N ^ 4 * p * W ^ 4
    - 14 * N ^ 3 * p * W ^ 4 + 36 * N ^ 2 * p * W ^ 4 - 13 * N ^ 2 * p * W ^ 2 - 40 * N * p * W ^ 4
    + 48 * N * p * W ^ 2 + 16 * p * W ^ 4 - 44 * p * W ^ 2) * I_sq

/-- P_I on the right: false at j = 3, ν = 1, w = 0, where P_I = 0 ≠ P_R (check_d.py, part 4). -/
theorem wrong_PRm2_cast (j nu w : ℝ) : PRm2 (j : ℂ) (nu : ℂ) (w : ℂ) = ((PIm2 j nu w : ℝ) : ℂ) := by
  simp only [PRm2]
  push_cast
  ring

/-- P_R on the right: false at j = 3, ν = 1, w = 0, where P_I = 0 ≠ P_R (check_d.py, part 4). -/
theorem wrong_PIm2_cast (j nu w : ℝ) : PIm2 (j : ℂ) (nu : ℂ) (w : ℂ) = ((PRm2 j nu w : ℝ) : ℂ) := by
  simp only [PIm2]
  push_cast
  ring

/-- j⁴ in place of j³: false at ν = 2, j = 3, w = 0 (check_d.py, part 4). -/
theorem wrong_PRm2_scale (nu j w : ℝ) (hnu : nu ≠ 0) (hj : j ≠ 0) :
    PRm2 j nu w = j ^ 4 * nu ^ 1 * ev (1 / nu) (nu / j) w famM2.nR := by
  simp only [famM2, ev, PRm2]
  push_cast
  field_simp
  ring

/-- j⁴ in place of j³: false at ν = 2, j = 3, w = 1 (check_d.py, part 4). -/
theorem wrong_PIm2_scale (nu j w : ℝ) (hnu : nu ≠ 0) (hj : j ≠ 0) :
    PIm2 j nu w = j ^ 4 * nu ^ 1 * ev (1 / nu) (nu / j) w famM2.nI := by
  simp only [famM2, ev, PIm2]
  push_cast
  field_simp
  ring

/-- j⁹ in place of j¹⁰: false at w = 0, ν = 1, j = 3 (check_d.py, part 4). -/
theorem wrong_prod_scale_m2 (w nu j : ℝ) (hnu : nu ≠ 0) (hj : j ≠ 0) :
    PF w nu (nu - 2) j = j ^ 9 * evP (1 / nu) (nu / j) w famM2.Fs := by
  simp only [famM2, evP, ev, PF]
  push_cast
  field_simp
  ring

/-- 0 < j in place of 2 < j: false at ν = j = 1, w = 0, where the factor (2j − 2)² + (λw)² vanishes (check_d.py, part
4). -/
theorem wrong_evP_pos_m2 (nu j w : ℝ) (hnu : 0 < nu) (hj : 0 < j) : 0 < evP (1 / nu) (nu / j) w famM2.Fs := by
  have hp := PF_pos w nu (nu - 2) hj
  rw [prod_scale_m2 w nu j hnu.ne' (by linarith)] at hp
  exact pos_of_mul_pos_right hp (by positivity)

/-- j³ in place of j⁴: false at w = ω, ν = 3, j = 10, p = 1 (check_d.py, part 4). -/
theorem wrong_norm_C_sq_m2 (nu j w p : ℝ) (hnu : 2 < nu) (hj : 2 < j) (hw : w ≠ 0) :
    ‖Cg (M3 (nu - 2) p) w nu id 2 (j : ℂ)‖ ^ 2 * (16 * j ^ 3 * evP (1 / nu) (nu / j) w famM2.Fs)
      = p ^ 2 * nu ^ (2 * 1) * (ev (1 / nu) (nu / j) w famM2.nR ^ 2 + ev (1 / nu) (nu / j) w famM2.nI ^ 2) := by
  have hj0 : (0 : ℝ) < j := by linarith
  have hn0 : nu ≠ 0 := by intro h; linarith
  have hQ := Cg_mul_m2 w nu p hj hw
  rw [PRm2_cast, PIm2_cast] at hQ
  have hN := norm_id hQ
  rw [sq_norm_Pr, prod_scale_m2 w nu j hn0 hj0.ne', PRm2_scale nu j w hn0 hj0.ne',
    PIm2_scale nu j w hn0 hj0.ne'] at hN
  apply mul_left_cancel₀ (pow_ne_zero 6 hj0.ne')
  linear_combination hN

/-- S′ = 47 / 100 in place of S: false at ν = 1000, j = 1000000, p = 1, the point of `control_S_m2` (check_d.py, part
4). -/
theorem wrong_C_m2_le (nu j : ℕ) (p : ℝ) (hnu : 3 ≤ nu) (hjn : 2 * nu ≤ j) :
    ‖Cg (M3 ((nu : ℝ) - 2) p) ω nu id 2 j‖ ≤ 47 / 100 * |p| * (nu : ℝ) / (j : ℝ) ^ 2 := by
  have hnu' : (3 : ℝ) ≤ nu := by exact_mod_cast hnu
  have hjn' : 2 * (nu : ℝ) ≤ j := by exact_mod_cast hjn
  have hj : (2 : ℝ) < j := by linarith
  have hj0 : (0 : ℝ) < j := by linarith
  have hn0 : (0 : ℝ) < nu := by linarith
  have hw : ω ≠ 0 := (lt_of_lt_of_le (by norm_num) Route3Sup.ω_ge).ne'
  rw [show ((j : ℕ) : ℂ) = (((j : ℕ) : ℝ) : ℂ) from (Complex.ofReal_natCast j).symm]
  have hE := evP_pos_m2 nu j ω hn0 hj
  have hsq := norm_C_sq_m2 nu j ω p (by linarith) hj hw
  have hcov := famM2.cover_sound (n := 28) (by norm_num) (by norm_num) famM2_cover (s := 1 / (nu : ℝ))
    (u := (nu : ℝ) / j) (w := ω) (by positivity) (by rw [div_le_iff₀ hn0]; linarith) (by positivity)
    (by rw [div_le_iff₀ hj0]; linarith) (by push_cast; exact Route3Sup.ω_ge) (by push_cast; exact Route3Sup.ω_le)
  have hK : ((famM2.K : ℚ) : ℝ) = 16 * (56383 / 100000) ^ 2 := by
    simp only [famM2]
    push_cast
    ring
  rw [hK] at hcov
  simpa only [pow_one] using bound_of 1 hj0 hE (by norm_num) (by norm_num) hn0.le hsq hcov

/-- 9 × 9 boxes in place of 13 × 13: false, the row 0 of that grid fails `Fam.ok` (check_d.py, part 3). -/
theorem wrong_famM0_cover : famM0.cover 8 (38221 / 10000) (38222 / 10000) = true :=
  cover_of_rows famM0 fun a ha => by
    interval_cases a
    exacts [famM0_row0, famM0_row1, famM0_row2, famM0_row3, famM0_row4, famM0_row5, famM0_row6, famM0_row7, famM0_row8,
      famM0_row9, famM0_row10, famM0_row11, famM0_row12]

/-- the sign of F₂ flipped: false at p = 1 (check_d.py, part 4). -/
theorem wrong_F2_m0 (nu : ℝ) (p : ℂ) : (M3 (nu - 2) p).F2 nu 0 = I * p / 2 := by
  simp only [Inputs.F2, M3, Fin.sum_univ_three, lab, amp, deg]
  simp
  ring_nf
  simp
  ring

/-- the single term's F₂ negated: false at w = ω, ν = 3, J = 10, p = 1 (check_d.py, part 4). -/
theorem wrong_Cg_m0 (w nu : ℝ) (p J : ℂ) :
    Cg (M3 (nu - 2) p) w nu id 0 J = far w nu (-I) (-I) p J + far w nu (-I) (-I) p J
      + near w nu 1 (nu - 2) 1 (-I) p (-I) J + far w nu (-I) p (-I) J + near w nu (nu - 2) 1 1 p (-I) (-I) J
      + far w nu p (-I) (-I) J + single w nu 1 1 1 (I * p / 2) (-I) J := by
  have hF := F2_m0 nu p
  simp only [Cg, Fin.sum_univ_three, adm_M3, trip_minus, hF]
  simp [M3, lab, amp]
  ring

/-- P_R − iP_I in place of P_R + iP_I: false at w = ω, ν = 3, j = 10, p = 1 (check_d.py, part 4). -/
theorem wrong_Cg_mul_m0 (w nu : ℝ) (p : ℂ) {j : ℝ} (hj : 2 < j) (hnu : 2 < nu) (hw : w ≠ 0) :
    ((64 : ℝ) : ℂ) * (Cg (M3 (nu - 2) p) w nu id 0 (j : ℂ) * Pr w nu 1 j)
      = p * (PRm0 (j : ℂ) nu w - I * PIm0 (j : ℂ) nu w) := by
  rw [Cg_m0]
  simp only [add_mul, near_mul _ _ _ _ _ _ _ _ hj, far_mul _ _ _ _ _ _ hj,
    single_mul w nu 1 _ _ hj (by intro h; linarith) hw]
  simp only [NP, T1, al, be, PRm0, PIm0]
  push_cast
  generalize (j : ℂ) = J
  generalize (nu : ℂ) = N
  generalize (w : ℂ) = W
  linear_combination (-4 * J ^ 3 * I ^ 2 * N ^ 2 * p * W ^ 2 + 16 * J ^ 3 * I ^ 2 * N * p * W ^ 2
    - 20 * J ^ 3 * I ^ 2 * p * W ^ 2 - 12 * J ^ 3 * I * N * p * W + 28 * J ^ 3 * I * p * W
    + 4 * J ^ 3 * N ^ 2 * p * W ^ 2 - 16 * J ^ 3 * N * p * W ^ 2 + 20 * J ^ 3 * p * W ^ 2 - 56 * J ^ 3 * p
    - J ^ 2 * I ^ 3 * N ^ 3 * p * W ^ 3 + 3 * J ^ 2 * I ^ 3 * N ^ 2 * p * W ^ 3 - J ^ 2 * I ^ 3 * N * p * W ^ 3
    - 5 * J ^ 2 * I ^ 3 * p * W ^ 3 - 3 * J ^ 2 * I ^ 2 * N ^ 2 * p * W ^ 2 + 4 * J ^ 2 * I ^ 2 * N * p * W ^ 2
    + 23 * J ^ 2 * I ^ 2 * p * W ^ 2 + J ^ 2 * I * N ^ 3 * p * W ^ 3 - 3 * J ^ 2 * I * N ^ 2 * p * W ^ 3
    + J ^ 2 * I * N * p * W ^ 3 - 4 * J ^ 2 * I * N * p * W + 5 * J ^ 2 * I * p * W ^ 3 - 80 * J ^ 2 * I * p * W
    + 3 * J ^ 2 * N ^ 2 * p * W ^ 2 - 4 * J ^ 2 * N * p * W ^ 2 - 23 * J ^ 2 * p * W ^ 2 + 60 * J ^ 2 * p
    + J * I ^ 3 * N ^ 3 * p * W ^ 3 - 5 * J * I ^ 3 * N ^ 2 * p * W ^ 3 + 13 * J * I ^ 3 * N * p * W ^ 3
    + 3 * J * I ^ 3 * p * W ^ 3 + 7 * J * I ^ 2 * N ^ 2 * p * W ^ 2 - 28 * J * I ^ 2 * N * p * W ^ 2
    - 17 * J * I ^ 2 * p * W ^ 2 - J * I * N ^ 3 * p * W ^ 3 + 5 * J * I * N ^ 2 * p * W ^ 3
    - 13 * J * I * N * p * W ^ 3 + 16 * J * I * N * p * W - 3 * J * I * p * W ^ 3 + 40 * J * I * p * W
    - 7 * J * N ^ 2 * p * W ^ 2 + 28 * J * N * p * W ^ 2 + 17 * J * p * W ^ 2 - 4 * J * p + I ^ 4 * N * p * W ^ 4
    + I ^ 4 * p * W ^ 4 - 3 * I ^ 3 * N * p * W ^ 3 - 6 * I ^ 3 * p * W ^ 3 - I ^ 2 * N * p * W ^ 4
    + 2 * I ^ 2 * N * p * W ^ 2 - I ^ 2 * p * W ^ 4 + 11 * I ^ 2 * p * W ^ 2 + 3 * I * N * p * W ^ 3
    + 6 * I * p * W ^ 3 - 6 * I * p * W + N * p * W ^ 4 - 2 * N * p * W ^ 2 + p * W ^ 4 - 11 * p * W ^ 2) * I_sq

/-- P_I on the right: false at j = 3, ν = 1, w = 0, where P_I = 0 ≠ P_R (check_d.py, part 4). -/
theorem wrong_PRm0_cast (j nu w : ℝ) : PRm0 (j : ℂ) (nu : ℂ) (w : ℂ) = ((PIm0 j nu w : ℝ) : ℂ) := by
  simp only [PRm0]
  push_cast
  ring

/-- P_R on the right: false at j = 3, ν = 1, w = 0, where P_I = 0 ≠ P_R (check_d.py, part 4). -/
theorem wrong_PIm0_cast (j nu w : ℝ) : PIm0 (j : ℂ) (nu : ℂ) (w : ℂ) = ((PRm0 j nu w : ℝ) : ℂ) := by
  simp only [PIm0]
  push_cast
  ring

/-- j⁴ in place of j³: false at ν = 2, j = 3, w = 0 (check_d.py, part 4). -/
theorem wrong_PRm0_scale (nu j w : ℝ) (hnu : nu ≠ 0) (hj : j ≠ 0) :
    PRm0 j nu w = j ^ 4 * nu ^ 2 * ev (1 / nu) (nu / j) w famM0.nR := by
  simp only [famM0, ev, PRm0]
  push_cast
  field_simp
  ring

/-- j⁴ in place of j³: false at ν = 2, j = 3, w = 1 (check_d.py, part 4). -/
theorem wrong_PIm0_scale (nu j w : ℝ) (hnu : nu ≠ 0) (hj : j ≠ 0) :
    PIm0 j nu w = j ^ 4 * nu ^ 2 * ev (1 / nu) (nu / j) w famM0.nI := by
  simp only [famM0, ev, PIm0]
  push_cast
  field_simp
  ring

/-- j⁹ in place of j¹⁰: false at w = 0, ν = 1, j = 3 (check_d.py, part 4). -/
theorem wrong_prod_scale_m0 (w nu j : ℝ) (hnu : nu ≠ 0) (hj : j ≠ 0) :
    PF w nu 1 j = j ^ 9 * evP (1 / nu) (nu / j) w famM0.Fs := by
  simp only [famM0, evP, ev, PF]
  push_cast
  field_simp
  ring

/-- 0 < j in place of 2 < j: false at ν = j = 1, w = 0, where the factor (2j − 2)² + (λw)² vanishes (check_d.py, part
4). -/
theorem wrong_evP_pos_m0 (nu j w : ℝ) (hnu : 0 < nu) (hj : 0 < j) : 0 < evP (1 / nu) (nu / j) w famM0.Fs := by
  have hp := PF_pos w nu 1 hj
  rw [prod_scale_m0 w nu j hnu.ne' (by linarith)] at hp
  exact pos_of_mul_pos_right hp (by positivity)

/-- j³ in place of j⁴: false at w = ω, ν = 3, j = 10, p = 1 (check_d.py, part 4). -/
theorem wrong_norm_C_sq_m0 (nu j w p : ℝ) (hnu : 2 < nu) (hj : 2 < j) (hw : w ≠ 0) :
    ‖Cg (M3 (nu - 2) p) w nu id 0 (j : ℂ)‖ ^ 2 * (4 * j ^ 3 * evP (1 / nu) (nu / j) w famM0.Fs)
      = p ^ 2 * nu ^ (2 * 2) * (ev (1 / nu) (nu / j) w famM0.nR ^ 2 + ev (1 / nu) (nu / j) w famM0.nI ^ 2) := by
  have hj0 : (0 : ℝ) < j := by linarith
  have hn0 : nu ≠ 0 := by intro h; linarith
  have hQ := Cg_mul_m0 w nu p hj hnu hw
  rw [PRm0_cast, PIm0_cast] at hQ
  have hN := norm_id hQ
  rw [sq_norm_Pr, prod_scale_m0 w nu j hn0 hj0.ne', PRm0_scale nu j w hn0 hj0.ne',
    PIm0_scale nu j w hn0 hj0.ne'] at hN
  apply mul_left_cancel₀ (pow_ne_zero 6 hj0.ne')
  linear_combination hN

/-- S′ = 9 / 10 in place of S: false at ν = 1000, j = 1000000, p = 1, the point of `control_S_m0` (check_d.py, part 4).
-/
theorem wrong_C_m0_le (nu j : ℕ) (p : ℝ) (hnu : 3 ≤ nu) (hjn : 2 * nu ≤ j) :
    ‖Cg (M3 ((nu : ℝ) - 2) p) ω nu id 0 j‖ ≤ 9 / 10 * |p| * (nu : ℝ) ^ 2 / (j : ℝ) ^ 2 := by
  have hnu' : (3 : ℝ) ≤ nu := by exact_mod_cast hnu
  have hjn' : 2 * (nu : ℝ) ≤ j := by exact_mod_cast hjn
  have hj : (2 : ℝ) < j := by linarith
  have hj0 : (0 : ℝ) < j := by linarith
  have hn0 : (0 : ℝ) < nu := by linarith
  have hw : ω ≠ 0 := (lt_of_lt_of_le (by norm_num) Route3Sup.ω_ge).ne'
  rw [show ((j : ℕ) : ℂ) = (((j : ℕ) : ℝ) : ℂ) from (Complex.ofReal_natCast j).symm]
  have hE := evP_pos_m0 nu j ω hn0 hj
  have hsq := norm_C_sq_m0 nu j ω p (by linarith) hj hw
  have hcov := famM0.cover_sound (n := 12) (by norm_num) (by norm_num) famM0_cover (s := 1 / (nu : ℝ))
    (u := (nu : ℝ) / j) (w := ω) (by positivity) (by rw [div_le_iff₀ hn0]; linarith) (by positivity)
    (by rw [div_le_iff₀ hj0]; linarith) (by push_cast; exact Route3Sup.ω_ge) (by push_cast; exact Route3Sup.ω_le)
  have hK : ((famM0.K : ℚ) : ℝ) = 4 * (92291 / 100000) ^ 2 := by
    simp only [famM0]
    push_cast
    ring
  rw [hK] at hcov
  exact bound_of 2 hj0 hE (by norm_num) (by norm_num) hn0.le hsq hcov

/-- S′ at one index: false at i = 1 (the family m0), ν = 1000, j = 10⁶, p = 1 (check_d.py, part 4). -/
theorem wrong_hC_minus_all (nu j : ℕ) (p : ℝ) (hnu : 3 ≤ nu) (hjn : 2 * nu ≤ j) :
    ∀ i, ‖![Cg (M3 ((nu : ℝ) - 2) p) ω nu id 2 j, Cg (M3 ((nu : ℝ) - 2) p) ω nu id 0 j] i‖
      ≤ ![56383 / 100000, 9 / 10] i * |p| * (nu : ℝ) ^ ![1, 2] i / (j : ℝ) ^ 2 := by
  intro i
  fin_cases i
  · simpa using C_m2_le nu j p hnu hjn
  · simpa using C_m0_le nu j p hnu hjn

/-- p in place of |p|: false at ν = 3, j = 10, p = −1, where the right side is negative (check_d.py, part 4). -/
theorem wrong_tail_split_minus_WC (nu j : ℕ) (p : ℝ) (hnu : 3 ≤ nu) (hj : 10 ≤ j) (hjn : 2 * nu ≤ j) :
    ‖dR (M3 ((nu : ℝ) - 2) p) ω nu j‖ ≤ 284492 / 10000 * p * nu / (j : ℝ) ^ 2 :=
  Route3W.tail_split_minus_W nu j p hnu hj hjn (hC_minus_all nu j p hnu hjn)

end

end DSS.Route3SupMinus
