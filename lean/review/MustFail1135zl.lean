import DSS

/-!
#1135: 52 mutated statements under the proof scripts of the true ones in `DSS/Route3SupZero.lean` and
`DSS/Route3SupPlus.lean` other than their rows (route 3's hC, §10.2's sups for μ = ν and μ = ν + 2, FORMAL.md row 21;
the controls are not copied). This file must NOT compile. From `lean/`:

    lake env lean review/MustFail1135zl.lean      -- exit 1, with 52 errors (a script can fail at several steps)

It shows that those proof scripts do not close a false goal. Each mutated statement is false at the point its
docstring names. Made by the scratch script `mkmustfail1135zk.py`, which copies each true theorem and changes only
its statement.
-/

namespace DSS.Route3SupZero

open Complex Finset DSS.Route3 DSS.Route3Split DSS.Route3Interior DSS.Route3Sup DSS.Route3SupG
open DSS.Route3Cancel (near far single r0 r1 r2 T1 Inputs A al be facts A_sub1 A_sub2)

noncomputable section

/-- 29 × 29 boxes in place of 33 × 33: false, the row 28 of that grid fails `Fam.ok` (check_d.py, part 3). -/
theorem wrong_famZ1_cover : famZ1.cover 28 (38221 / 10000) (38222 / 10000) = true :=
  cover_of_rows famZ1 fun a ha => by
    interval_cases a
    exacts [famZ1_row0, famZ1_row1, famZ1_row2, famZ1_row3, famZ1_row4, famZ1_row5, famZ1_row6, famZ1_row7, famZ1_row8,
      famZ1_row9, famZ1_row10, famZ1_row11, famZ1_row12, famZ1_row13, famZ1_row14, famZ1_row15, famZ1_row16,
      famZ1_row17, famZ1_row18, famZ1_row19, famZ1_row20, famZ1_row21, famZ1_row22, famZ1_row23, famZ1_row24,
      famZ1_row25, famZ1_row26, famZ1_row27, famZ1_row28, famZ1_row29, famZ1_row30, famZ1_row31, famZ1_row32]

/-- the sign of F₂ flipped: false at p = 1 (check_d.py, part 4). -/
theorem wrong_F2_z1 (nu : ℝ) (p : ℂ) : (M3 nu p).F2 nu 1 = I * p / 2 := by
  simp only [Inputs.F2, M3, Fin.sum_univ_three, lab, amp, deg]
  simp
  ring_nf
  norm_num
  ring

/-- the single term's F₂ negated: false at w = ω, ν = 3, J = 10, p = 1 (check_d.py, part 4). -/
theorem wrong_Cg_z1 (w nu : ℝ) (p J : ℂ) :
    Cg (M3 nu p) w nu id 1 J = far w nu (-I) I p J + far w nu I (-I) p J + near w nu 1 nu (-1) (-I) p I J
      + far w nu I p (-I) J + near w nu nu 1 (-1) p (-I) I J + far w nu p I (-I) J
      + single w nu (-1) 1 1 (I * p / 2) I J := by
  have hF := F2_z1 nu p
  simp only [Cg, Fin.sum_univ_three, adm_M3, trip_zero, hF]
  simp [M3, lab, amp]
  ring

/-- P_R − iP_I in place of P_R + iP_I: false at w = ω, ν = 3, j = 10, p = 1 (check_d.py, part 4). -/
theorem wrong_Cg_mul_z1 (w nu : ℝ) (p : ℂ) {j : ℝ} (hj : 2 < j) (hnu : 2 < nu) (hw : w ≠ 0) :
    ((64 : ℝ) : ℂ) * (Cg (M3 nu p) w nu id 1 (j : ℂ) * Pr w nu (-1) j)
      = p * (PRz1 (j : ℂ) nu w - I * PIz1 (j : ℂ) nu w) := by
  rw [Cg_z1]
  simp only [add_mul, near_mul _ _ _ _ _ _ _ _ hj, far_mul _ _ _ _ _ _ hj,
    single_mul w nu (-1) _ _ hj (by intro h; linarith) hw]
  simp only [NP, T1, al, be, PRz1, PIz1]
  push_cast
  generalize (j : ℂ) = J
  generalize (nu : ℂ) = N
  generalize (w : ℂ) = W
  linear_combination (4 * J ^ 3 * I ^ 2 * N ^ 2 * p * W ^ 2 + 4 * J ^ 3 * I ^ 2 * p * W ^ 2
    + 12 * J ^ 3 * I * N * p * W + 28 * J ^ 3 * I * p * W - 4 * J ^ 3 * N ^ 2 * p * W ^ 2 - 4 * J ^ 3 * p * W ^ 2
    + 56 * J ^ 3 * p + J ^ 2 * I ^ 3 * N ^ 3 * p * W ^ 3 - J ^ 2 * I ^ 3 * N ^ 2 * p * W ^ 3
    + J ^ 2 * I ^ 3 * N * p * W ^ 3 - J ^ 2 * I ^ 3 * p * W ^ 3 + 3 * J ^ 2 * I ^ 2 * N ^ 2 * p * W ^ 2
    + 4 * J ^ 2 * I ^ 2 * N * p * W ^ 2 - 23 * J ^ 2 * I ^ 2 * p * W ^ 2 - J ^ 2 * I * N ^ 3 * p * W ^ 3
    + J ^ 2 * I * N ^ 2 * p * W ^ 3 - J ^ 2 * I * N * p * W ^ 3 + 4 * J ^ 2 * I * N * p * W + J ^ 2 * I * p * W ^ 3
    - 80 * J ^ 2 * I * p * W - 3 * J ^ 2 * N ^ 2 * p * W ^ 2 - 4 * J ^ 2 * N * p * W ^ 2 + 23 * J ^ 2 * p * W ^ 2
    - 60 * J ^ 2 * p - J * I ^ 3 * N ^ 3 * p * W ^ 3 - J * I ^ 3 * N ^ 2 * p * W ^ 3 - 5 * J * I ^ 3 * N * p * W ^ 3
    + 7 * J * I ^ 3 * p * W ^ 3 - 7 * J * I ^ 2 * N ^ 2 * p * W ^ 2 - 12 * J * I ^ 2 * N * p * W ^ 2
    + 33 * J * I ^ 2 * p * W ^ 2 + J * I * N ^ 3 * p * W ^ 3 + J * I * N ^ 2 * p * W ^ 3 + 5 * J * I * N * p * W ^ 3
    - 16 * J * I * N * p * W - 7 * J * I * p * W ^ 3 + 40 * J * I * p * W + 7 * J * N ^ 2 * p * W ^ 2
    + 12 * J * N * p * W ^ 2 - 33 * J * p * W ^ 2 + 4 * J * p + I ^ 4 * N * p * W ^ 4 - I ^ 4 * p * W ^ 4
    + 3 * I ^ 3 * N * p * W ^ 3 - 6 * I ^ 3 * p * W ^ 3 - I ^ 2 * N * p * W ^ 4 + 2 * I ^ 2 * N * p * W ^ 2
    + I ^ 2 * p * W ^ 4 - 11 * I ^ 2 * p * W ^ 2 - 3 * I * N * p * W ^ 3 + 6 * I * p * W ^ 3 - 6 * I * p * W
    + N * p * W ^ 4 - 2 * N * p * W ^ 2 - p * W ^ 4 + 11 * p * W ^ 2) * I_sq

/-- P_I on the right: false at j = 3, ν = 1, w = 0, where P_I = 0 ≠ P_R (check_d.py, part 4). -/
theorem wrong_PRz1_cast (j nu w : ℝ) : PRz1 (j : ℂ) (nu : ℂ) (w : ℂ) = ((PIz1 j nu w : ℝ) : ℂ) := by
  simp only [PRz1]
  push_cast
  ring

/-- P_R on the right: false at j = 3, ν = 1, w = 0, where P_I = 0 ≠ P_R (check_d.py, part 4). -/
theorem wrong_PIz1_cast (j nu w : ℝ) : PIz1 (j : ℂ) (nu : ℂ) (w : ℂ) = ((PRz1 j nu w : ℝ) : ℂ) := by
  simp only [PIz1]
  push_cast
  ring

/-- j⁴ in place of j³: false at ν = 2, j = 3, w = 0 (check_d.py, part 4). -/
theorem wrong_PRz1_scale (nu j w : ℝ) (hnu : nu ≠ 0) (hj : j ≠ 0) :
    PRz1 j nu w = j ^ 4 * nu ^ 2 * ev (1 / nu) (nu / j) w famZ1.nR := by
  simp only [famZ1, ev, PRz1]
  push_cast
  field_simp
  ring

/-- j⁴ in place of j³: false at ν = 2, j = 3, w = 1 (check_d.py, part 4). -/
theorem wrong_PIz1_scale (nu j w : ℝ) (hnu : nu ≠ 0) (hj : j ≠ 0) :
    PIz1 j nu w = j ^ 4 * nu ^ 2 * ev (1 / nu) (nu / j) w famZ1.nI := by
  simp only [famZ1, ev, PIz1]
  push_cast
  field_simp
  ring

/-- j⁹ in place of j¹⁰: false at w = 0, ν = 1, j = 3 (check_d.py, part 4). -/
theorem wrong_prod_scale_z1 (w nu j : ℝ) (hnu : nu ≠ 0) (hj : j ≠ 0) :
    PF w nu (-1) j = j ^ 9 * evP (1 / nu) (nu / j) w famZ1.Fs := by
  simp only [famZ1, evP, ev, PF]
  push_cast
  field_simp
  ring

/-- 0 < j in place of 2 < j: false at ν = j = 1, w = 0, where the factor (2j − 2)² + (λw)² vanishes (check_d.py, part
4). -/
theorem wrong_evP_pos_z1 (nu j w : ℝ) (hnu : 0 < nu) (hj : 0 < j) : 0 < evP (1 / nu) (nu / j) w famZ1.Fs := by
  have hp := PF_pos w nu (-1) hj
  rw [prod_scale_z1 w nu j hnu.ne' (by linarith)] at hp
  exact pos_of_mul_pos_right hp (by positivity)

/-- j³ in place of j⁴: false at w = ω, ν = 3, j = 10, p = 1 (check_d.py, part 4). -/
theorem wrong_norm_C_sq_z1 (nu j w p : ℝ) (hnu : 2 < nu) (hj : 2 < j) (hw : w ≠ 0) :
    ‖Cg (M3 nu p) w nu id 1 (j : ℂ)‖ ^ 2 * (4 * j ^ 3 * evP (1 / nu) (nu / j) w famZ1.Fs)
      = p ^ 2 * nu ^ (2 * 2) * (ev (1 / nu) (nu / j) w famZ1.nR ^ 2 + ev (1 / nu) (nu / j) w famZ1.nI ^ 2) := by
  have hj0 : (0 : ℝ) < j := by linarith
  have hn0 : nu ≠ 0 := by intro h; linarith
  have hQ := Cg_mul_z1 w nu p hj hnu hw
  rw [PRz1_cast, PIz1_cast] at hQ
  have hN := norm_id hQ
  rw [sq_norm_Pr, prod_scale_z1 w nu j hn0 hj0.ne', PRz1_scale nu j w hn0 hj0.ne',
    PIz1_scale nu j w hn0 hj0.ne'] at hN
  apply mul_left_cancel₀ (pow_ne_zero 6 hj0.ne')
  linear_combination hN

/-- S′ = 101 / 100 in place of S: false at ν = 3, j = 1000000, p = 1, the point of `control_S_z1` (check_d.py, part 4).
-/
theorem wrong_C_z1_le (nu j : ℕ) (p : ℝ) (hnu : 3 ≤ nu) (hjn : 2 * nu ≤ j) :
    ‖Cg (M3 (nu : ℝ) p) ω nu id 1 j‖ ≤ 101 / 100 * |p| * (nu : ℝ) ^ 2 / (j : ℝ) ^ 2 := by
  have hnu' : (3 : ℝ) ≤ nu := by exact_mod_cast hnu
  have hjn' : 2 * (nu : ℝ) ≤ j := by exact_mod_cast hjn
  have hj : (2 : ℝ) < j := by linarith
  have hj0 : (0 : ℝ) < j := by linarith
  have hn0 : (0 : ℝ) < nu := by linarith
  have hw : ω ≠ 0 := (lt_of_lt_of_le (by norm_num) Route3Sup.ω_ge).ne'
  rw [show ((j : ℕ) : ℂ) = (((j : ℕ) : ℝ) : ℂ) from (Complex.ofReal_natCast j).symm]
  have hE := evP_pos_z1 nu j ω hn0 hj
  have hsq := norm_C_sq_z1 nu j ω p (by linarith) hj hw
  have hcov := famZ1.cover_sound (n := 32) (by norm_num) (by norm_num) famZ1_cover (s := 1 / (nu : ℝ))
    (u := (nu : ℝ) / j) (w := ω) (by positivity) (by rw [div_le_iff₀ hn0]; linarith) (by positivity)
    (by rw [div_le_iff₀ hj0]; linarith) (by push_cast; exact Route3Sup.ω_ge) (by push_cast; exact Route3Sup.ω_le)
  have hK : ((famZ1.K : ℚ) : ℝ) = 4 * (10454 / 10000) ^ 2 := by
    simp only [famZ1]
    push_cast
    ring
  rw [hK] at hcov
  exact bound_of 2 hj0 hE (by norm_num) (by norm_num) hn0.le hsq hcov

/-- 17 × 17 boxes in place of 21 × 21: false, the row 14 of that grid fails `Fam.ok` (check_d.py, part 3). -/
theorem wrong_famZ0_cover : famZ0.cover 16 (38221 / 10000) (38222 / 10000) = true :=
  cover_of_rows famZ0 fun a ha => by
    interval_cases a
    exacts [famZ0_row0, famZ0_row1, famZ0_row2, famZ0_row3, famZ0_row4, famZ0_row5, famZ0_row6, famZ0_row7, famZ0_row8,
      famZ0_row9, famZ0_row10, famZ0_row11, famZ0_row12, famZ0_row13, famZ0_row14, famZ0_row15, famZ0_row16,
      famZ0_row17, famZ0_row18, famZ0_row19, famZ0_row20]

/-- the sign of F₂ flipped: false at p = 1 (check_d.py, part 4). -/
theorem wrong_F2_z0 (nu : ℝ) (p : ℂ) : (M3 nu p).F2 nu 0 = -(I * p) / 2 := by
  simp only [Inputs.F2, M3, Fin.sum_univ_three, lab, amp, deg]
  simp
  ring_nf
  norm_num
  ring

/-- the single term's F₂ negated: false at w = ω, ν = 3, J = 10, p = 1 (check_d.py, part 4). -/
theorem wrong_Cg_z0 (w nu : ℝ) (p J : ℂ) :
    Cg (M3 nu p) w nu id 0 J = far w nu (-I) I p J + far w nu I (-I) p J + far w nu (-I) p I J
      + near w nu (-1) nu 1 I p (-I) J + far w nu p (-I) I J + near w nu nu (-1) 1 p I (-I) J
      + single w nu 1 1 1 (-(I * p) / 2) (-I) J := by
  have hF := F2_z0 nu p
  simp only [Cg, Fin.sum_univ_three, adm_M3, trip_zero, hF]
  simp [M3, lab, amp]
  ring

/-- P_R − iP_I in place of P_R + iP_I: false at w = ω, ν = 3, j = 10, p = 1 (check_d.py, part 4). -/
theorem wrong_Cg_mul_z0 (w nu : ℝ) (p : ℂ) {j : ℝ} (hj : 2 < j) (hnu : 2 < nu) (hw : w ≠ 0) :
    ((64 : ℝ) : ℂ) * (Cg (M3 nu p) w nu id 0 (j : ℂ) * Pr w nu 1 j)
      = p * (PRz0 (j : ℂ) nu w - I * PIz0 (j : ℂ) nu w) := by
  rw [Cg_z0]
  simp only [add_mul, near_mul _ _ _ _ _ _ _ _ hj, far_mul _ _ _ _ _ _ hj,
    single_mul w nu 1 _ _ hj (by intro h; linarith) hw]
  simp only [NP, T1, al, be, PRz0, PIz0]
  push_cast
  generalize (j : ℂ) = J
  generalize (nu : ℂ) = N
  generalize (w : ℂ) = W
  linear_combination (4 * J ^ 3 * I ^ 2 * N ^ 2 * p * W ^ 2 + 4 * J ^ 3 * I ^ 2 * p * W ^ 2
    + 12 * J ^ 3 * I * N * p * W - 28 * J ^ 3 * I * p * W - 4 * J ^ 3 * N ^ 2 * p * W ^ 2 - 4 * J ^ 3 * p * W ^ 2
    + 56 * J ^ 3 * p + J ^ 2 * I ^ 3 * N ^ 3 * p * W ^ 3 + J ^ 2 * I ^ 3 * N ^ 2 * p * W ^ 3
    + J ^ 2 * I ^ 3 * N * p * W ^ 3 + J ^ 2 * I ^ 3 * p * W ^ 3 + 3 * J ^ 2 * I ^ 2 * N ^ 2 * p * W ^ 2
    - 4 * J ^ 2 * I ^ 2 * N * p * W ^ 2 - 23 * J ^ 2 * I ^ 2 * p * W ^ 2 - J ^ 2 * I * N ^ 3 * p * W ^ 3
    - J ^ 2 * I * N ^ 2 * p * W ^ 3 - J ^ 2 * I * N * p * W ^ 3 + 4 * J ^ 2 * I * N * p * W - J ^ 2 * I * p * W ^ 3
    + 80 * J ^ 2 * I * p * W - 3 * J ^ 2 * N ^ 2 * p * W ^ 2 + 4 * J ^ 2 * N * p * W ^ 2 + 23 * J ^ 2 * p * W ^ 2
    - 60 * J ^ 2 * p - J * I ^ 3 * N ^ 3 * p * W ^ 3 + J * I ^ 3 * N ^ 2 * p * W ^ 3 - 5 * J * I ^ 3 * N * p * W ^ 3
    - 7 * J * I ^ 3 * p * W ^ 3 - 7 * J * I ^ 2 * N ^ 2 * p * W ^ 2 + 12 * J * I ^ 2 * N * p * W ^ 2
    + 33 * J * I ^ 2 * p * W ^ 2 + J * I * N ^ 3 * p * W ^ 3 - J * I * N ^ 2 * p * W ^ 3 + 5 * J * I * N * p * W ^ 3
    - 16 * J * I * N * p * W + 7 * J * I * p * W ^ 3 - 40 * J * I * p * W + 7 * J * N ^ 2 * p * W ^ 2
    - 12 * J * N * p * W ^ 2 - 33 * J * p * W ^ 2 + 4 * J * p - I ^ 4 * N * p * W ^ 4 - I ^ 4 * p * W ^ 4
    + 3 * I ^ 3 * N * p * W ^ 3 + 6 * I ^ 3 * p * W ^ 3 + I ^ 2 * N * p * W ^ 4 - 2 * I ^ 2 * N * p * W ^ 2
    + I ^ 2 * p * W ^ 4 - 11 * I ^ 2 * p * W ^ 2 - 3 * I * N * p * W ^ 3 - 6 * I * p * W ^ 3 + 6 * I * p * W
    - N * p * W ^ 4 + 2 * N * p * W ^ 2 - p * W ^ 4 + 11 * p * W ^ 2) * I_sq

/-- P_I on the right: false at j = 3, ν = 1, w = 0, where P_I = 0 ≠ P_R (check_d.py, part 4). -/
theorem wrong_PRz0_cast (j nu w : ℝ) : PRz0 (j : ℂ) (nu : ℂ) (w : ℂ) = ((PIz0 j nu w : ℝ) : ℂ) := by
  simp only [PRz0]
  push_cast
  ring

/-- P_R on the right: false at j = 3, ν = 1, w = 0, where P_I = 0 ≠ P_R (check_d.py, part 4). -/
theorem wrong_PIz0_cast (j nu w : ℝ) : PIz0 (j : ℂ) (nu : ℂ) (w : ℂ) = ((PRz0 j nu w : ℝ) : ℂ) := by
  simp only [PIz0]
  push_cast
  ring

/-- j⁴ in place of j³: false at ν = 2, j = 3, w = 0 (check_d.py, part 4). -/
theorem wrong_PRz0_scale (nu j w : ℝ) (hnu : nu ≠ 0) (hj : j ≠ 0) :
    PRz0 j nu w = j ^ 4 * nu ^ 2 * ev (1 / nu) (nu / j) w famZ0.nR := by
  simp only [famZ0, ev, PRz0]
  push_cast
  field_simp
  ring

/-- j⁴ in place of j³: false at ν = 2, j = 3, w = 1 (check_d.py, part 4). -/
theorem wrong_PIz0_scale (nu j w : ℝ) (hnu : nu ≠ 0) (hj : j ≠ 0) :
    PIz0 j nu w = j ^ 4 * nu ^ 2 * ev (1 / nu) (nu / j) w famZ0.nI := by
  simp only [famZ0, ev, PIz0]
  push_cast
  field_simp
  ring

/-- j⁹ in place of j¹⁰: false at w = 0, ν = 1, j = 3 (check_d.py, part 4). -/
theorem wrong_prod_scale_z0 (w nu j : ℝ) (hnu : nu ≠ 0) (hj : j ≠ 0) :
    PF w nu 1 j = j ^ 9 * evP (1 / nu) (nu / j) w famZ0.Fs := by
  simp only [famZ0, evP, ev, PF]
  push_cast
  field_simp
  ring

/-- 0 < j in place of 2 < j: false at ν = j = 1, w = 0, where the factor (2j − 2)² + (λw)² vanishes (check_d.py, part
4). -/
theorem wrong_evP_pos_z0 (nu j w : ℝ) (hnu : 0 < nu) (hj : 0 < j) : 0 < evP (1 / nu) (nu / j) w famZ0.Fs := by
  have hp := PF_pos w nu 1 hj
  rw [prod_scale_z0 w nu j hnu.ne' (by linarith)] at hp
  exact pos_of_mul_pos_right hp (by positivity)

/-- j³ in place of j⁴: false at w = ω, ν = 3, j = 10, p = 1 (check_d.py, part 4). -/
theorem wrong_norm_C_sq_z0 (nu j w p : ℝ) (hnu : 2 < nu) (hj : 2 < j) (hw : w ≠ 0) :
    ‖Cg (M3 nu p) w nu id 0 (j : ℂ)‖ ^ 2 * (4 * j ^ 3 * evP (1 / nu) (nu / j) w famZ0.Fs)
      = p ^ 2 * nu ^ (2 * 2) * (ev (1 / nu) (nu / j) w famZ0.nR ^ 2 + ev (1 / nu) (nu / j) w famZ0.nI ^ 2) := by
  have hj0 : (0 : ℝ) < j := by linarith
  have hn0 : nu ≠ 0 := by intro h; linarith
  have hQ := Cg_mul_z0 w nu p hj hnu hw
  rw [PRz0_cast, PIz0_cast] at hQ
  have hN := norm_id hQ
  rw [sq_norm_Pr, prod_scale_z0 w nu j hn0 hj0.ne', PRz0_scale nu j w hn0 hj0.ne',
    PIz0_scale nu j w hn0 hj0.ne'] at hN
  apply mul_left_cancel₀ (pow_ne_zero 6 hj0.ne')
  linear_combination hN

/-- S′ = 91 / 100 in place of S: false at ν = 3, j = 1000000, p = 1, the point of `control_S_z0` (check_d.py, part 4).
-/
theorem wrong_C_z0_le (nu j : ℕ) (p : ℝ) (hnu : 3 ≤ nu) (hjn : 2 * nu ≤ j) :
    ‖Cg (M3 (nu : ℝ) p) ω nu id 0 j‖ ≤ 91 / 100 * |p| * (nu : ℝ) ^ 2 / (j : ℝ) ^ 2 := by
  have hnu' : (3 : ℝ) ≤ nu := by exact_mod_cast hnu
  have hjn' : 2 * (nu : ℝ) ≤ j := by exact_mod_cast hjn
  have hj : (2 : ℝ) < j := by linarith
  have hj0 : (0 : ℝ) < j := by linarith
  have hn0 : (0 : ℝ) < nu := by linarith
  have hw : ω ≠ 0 := (lt_of_lt_of_le (by norm_num) Route3Sup.ω_ge).ne'
  rw [show ((j : ℕ) : ℂ) = (((j : ℕ) : ℝ) : ℂ) from (Complex.ofReal_natCast j).symm]
  have hE := evP_pos_z0 nu j ω hn0 hj
  have hsq := norm_C_sq_z0 nu j ω p (by linarith) hj hw
  have hcov := famZ0.cover_sound (n := 20) (by norm_num) (by norm_num) famZ0_cover (s := 1 / (nu : ℝ))
    (u := (nu : ℝ) / j) (w := ω) (by positivity) (by rw [div_le_iff₀ hn0]; linarith) (by positivity)
    (by rw [div_le_iff₀ hj0]; linarith) (by push_cast; exact Route3Sup.ω_ge) (by push_cast; exact Route3Sup.ω_le)
  have hK : ((famZ0.K : ℚ) : ℝ) = 4 * (95300 / 100000) ^ 2 := by
    simp only [famZ0]
    push_cast
    ring
  rw [hK] at hcov
  exact bound_of 2 hj0 hE (by norm_num) (by norm_num) hn0.le hsq hcov

/-- S′ at one index: false at i = 1 (the family z1), ν = 3, j = 10⁶, p = 1 (check_d.py, part 4). -/
theorem wrong_hC_zero_all (nu j : ℕ) (p : ℝ) (hnu : 3 ≤ nu) (hjn : 2 * nu ≤ j) :
    ∀ i, ‖![Cg (M3 (nu : ℝ) p) ω nu id 2 j, Cg (M3 (nu : ℝ) p) ω nu id 1 j, Cg (M3 (nu : ℝ) p) ω nu id 0 j] i‖
      ≤ ![11028 / 10000, 101 / 100, 95300 / 100000] i * |p| * (nu : ℝ) ^ ![1, 2, 2] i / (j : ℝ) ^ 2 := by
  intro i
  fin_cases i
  · simpa using Route3Sup.C_zero_nu_le nu j p hnu hjn
  · simpa using C_z1_le nu j p hnu hjn
  · simpa using C_z0_le nu j p hnu hjn

/-- p in place of |p|: false at ν = 3, j = 10, p = −1, where the right side is negative (check_d.py, part 4). -/
theorem wrong_tail_split_zero_WC (nu j : ℕ) (p : ℝ) (hnu : 3 ≤ nu) (hj : 10 ≤ j) (hjn : 2 * nu ≤ j) :
    ‖dR (M3 (nu : ℝ) p) ω nu j‖ ≤ 568735 / 10000 * p * nu / (j : ℝ) ^ 2 :=
  Route3W.tail_split_zero_W nu j p hnu hj hjn (hC_zero_all nu j p hnu hjn)

end

end DSS.Route3SupZero

namespace DSS.Route3SupPlus

open Complex Finset DSS.Route3 DSS.Route3Split DSS.Route3Interior DSS.Route3Sup DSS.Route3SupG
open DSS.Route3Cancel (near far single r0 r1 r2 T1 Inputs A al be facts A_sub1 A_sub2)

noncomputable section

/-- 13 × 13 boxes in place of 17 × 17: false, the row 12 of that grid fails `Fam.ok` (check_d.py, part 3). -/
theorem wrong_famP2_cover : famP2.cover 12 (38221 / 10000) (38222 / 10000) = true :=
  cover_of_rows famP2 fun a ha => by
    interval_cases a
    exacts [famP2_row0, famP2_row1, famP2_row2, famP2_row3, famP2_row4, famP2_row5, famP2_row6, famP2_row7, famP2_row8,
      famP2_row9, famP2_row10, famP2_row11, famP2_row12, famP2_row13, famP2_row14, famP2_row15, famP2_row16]

/-- the sign of F₂ flipped: false at p = 1 (check_d.py, part 4). -/
theorem wrong_F2_p2 (nu : ℝ) (p : ℂ) : (M3 (nu + 2) p).F2 nu 2 = 1 / 4 := by
  simp only [Inputs.F2, M3, Fin.sum_univ_three, lab, amp, deg]
  simp
  norm_num

/-- the single term's F₂ negated: false at w = ω, ν = 3, J = 10, p = 1 (check_d.py, part 4). -/
theorem wrong_Cg_p2 (w nu : ℝ) (p J : ℂ) :
    Cg (M3 (nu + 2) p) w nu id 2 J = near w nu (-1) (-1) (nu + 2) I I p J + far w nu I p I J + far w nu p I I J
      + single w nu (nu + 2) 1 1 (1 / 4) p J := by
  have hF := F2_p2 nu p
  simp only [Cg, Fin.sum_univ_three, adm_M3, trip_plus, hF]
  simp [M3, lab, amp]

/-- P_R − iP_I in place of P_R + iP_I: false at w = ω, ν = 3, j = 10, p = 1 (check_d.py, part 4). -/
theorem wrong_Cg_mul_p2 (w nu : ℝ) (p : ℂ) {j : ℝ} (hj : 2 < j) (hw : w ≠ 0) :
    ((128 : ℝ) : ℂ) * (Cg (M3 (nu + 2) p) w nu id 2 (j : ℂ) * Pr w nu (nu + 2) j)
      = p * (PRp2 (j : ℂ) nu w - I * PIp2 (j : ℂ) nu w) := by
  rw [Cg_p2]
  simp only [add_mul, near_mul _ _ _ _ _ _ _ _ hj, far_mul _ _ _ _ _ _ hj,
    single_mul w nu (nu + 2) _ _ hj (by intro h; linarith) hw]
  simp only [NP, T1, al, be, PRp2, PIp2]
  push_cast
  generalize (j : ℂ) = J
  generalize (nu : ℂ) = N
  generalize (w : ℂ) = W
  linear_combination (-32 * J ^ 4 * p - 8 * J ^ 3 * I ^ 2 * p * W ^ 2 - 48 * J ^ 3 * I * N * p * W
    - 56 * J ^ 3 * I * p * W + 8 * J ^ 3 * p * W ^ 2 - 32 * J ^ 3 * p - 4 * J ^ 2 * I ^ 3 * N * p * W ^ 3
    - 4 * J ^ 2 * I ^ 3 * p * W ^ 3 - 24 * J ^ 2 * I ^ 2 * N ^ 2 * p * W ^ 2 - 68 * J ^ 2 * I ^ 2 * N * p * W ^ 2
    - 52 * J ^ 2 * I ^ 2 * p * W ^ 2 + 4 * J ^ 2 * I * N * p * W ^ 3 - 48 * J ^ 2 * I * N * p * W
    + 4 * J ^ 2 * I * p * W ^ 3 - 112 * J ^ 2 * I * p * W - 24 * J ^ 2 * N ^ 2 * p * W ^ 2
    - 100 * J ^ 2 * N * p * W ^ 2 - 92 * J ^ 2 * p * W ^ 2 + 80 * J ^ 2 * p - 4 * J * I ^ 3 * N ^ 3 * p * W ^ 3
    - 20 * J * I ^ 3 * N ^ 2 * p * W ^ 3 - 32 * J * I ^ 3 * N * p * W ^ 3 - 20 * J * I ^ 3 * p * W ^ 3
    - 28 * J * I ^ 2 * N ^ 2 * p * W ^ 2 - 124 * J * I ^ 2 * N * p * W ^ 2 - 116 * J * I ^ 2 * p * W ^ 2
    - 12 * J * I * N ^ 3 * p * W ^ 3 - 64 * J * I * N ^ 2 * p * W ^ 3 - 112 * J * I * N * p * W ^ 3
    + 76 * J * I * N * p * W - 60 * J * I * p * W ^ 3 + 128 * J * I * p * W + 46 * J * N ^ 2 * p * W ^ 2
    + 172 * J * N * p * W ^ 2 + 140 * J * p * W ^ 2 - 16 * J * p - 6 * I ^ 3 * N ^ 3 * p * W ^ 3
    - 36 * I ^ 3 * N ^ 2 * p * W ^ 3 - 72 * I ^ 3 * N * p * W ^ 3 - 48 * I ^ 3 * p * W ^ 3
    - 2 * I ^ 2 * N ^ 4 * p * W ^ 4 - 14 * I ^ 2 * N ^ 3 * p * W ^ 4 - 36 * I ^ 2 * N ^ 2 * p * W ^ 4
    + 18 * I ^ 2 * N ^ 2 * p * W ^ 2 - 40 * I ^ 2 * N * p * W ^ 4 + 72 * I ^ 2 * N * p * W ^ 2
    - 16 * I ^ 2 * p * W ^ 4 + 72 * I ^ 2 * p * W ^ 2 + 9 * I * N ^ 3 * p * W ^ 3 + 48 * I * N ^ 2 * p * W ^ 3
    + 84 * I * N * p * W ^ 3 - 12 * I * N * p * W + 48 * I * p * W ^ 3 - 24 * I * p * W + 2 * N ^ 4 * p * W ^ 4
    + 14 * N ^ 3 * p * W ^ 4 + 36 * N ^ 2 * p * W ^ 4 - 13 * N ^ 2 * p * W ^ 2 + 40 * N * p * W ^ 4
    - 48 * N * p * W ^ 2 + 16 * p * W ^ 4 - 44 * p * W ^ 2) * I_sq

/-- P_I on the right: false at j = 3, ν = 1, w = 0, where P_I = 0 ≠ P_R (check_d.py, part 4). -/
theorem wrong_PRp2_cast (j nu w : ℝ) : PRp2 (j : ℂ) (nu : ℂ) (w : ℂ) = ((PIp2 j nu w : ℝ) : ℂ) := by
  simp only [PRp2]
  push_cast
  ring

/-- P_R on the right: false at j = 3, ν = 1, w = 0, where P_I = 0 ≠ P_R (check_d.py, part 4). -/
theorem wrong_PIp2_cast (j nu w : ℝ) : PIp2 (j : ℂ) (nu : ℂ) (w : ℂ) = ((PRp2 j nu w : ℝ) : ℂ) := by
  simp only [PIp2]
  push_cast
  ring

/-- j⁴ in place of j³: false at ν = 2, j = 3, w = 0 (check_d.py, part 4). -/
theorem wrong_PRp2_scale (nu j w : ℝ) (hnu : nu ≠ 0) (hj : j ≠ 0) :
    PRp2 j nu w = j ^ 4 * nu ^ 1 * ev (1 / nu) (nu / j) w famP2.nR := by
  simp only [famP2, ev, PRp2]
  push_cast
  field_simp
  ring

/-- j⁴ in place of j³: false at ν = 2, j = 3, w = 1 (check_d.py, part 4). -/
theorem wrong_PIp2_scale (nu j w : ℝ) (hnu : nu ≠ 0) (hj : j ≠ 0) :
    PIp2 j nu w = j ^ 4 * nu ^ 1 * ev (1 / nu) (nu / j) w famP2.nI := by
  simp only [famP2, ev, PIp2]
  push_cast
  field_simp
  ring

/-- j⁹ in place of j¹⁰: false at w = 0, ν = 1, j = 3 (check_d.py, part 4). -/
theorem wrong_prod_scale_p2 (w nu j : ℝ) (hnu : nu ≠ 0) (hj : j ≠ 0) :
    PF w nu (nu + 2) j = j ^ 9 * evP (1 / nu) (nu / j) w famP2.Fs := by
  simp only [famP2, evP, ev, PF]
  push_cast
  field_simp
  ring

/-- 0 < j in place of 2 < j: false at ν = j = 1, w = 0, where the factor (2j − 2)² + (λw)² vanishes (check_d.py, part
4). -/
theorem wrong_evP_pos_p2 (nu j w : ℝ) (hnu : 0 < nu) (hj : 0 < j) : 0 < evP (1 / nu) (nu / j) w famP2.Fs := by
  have hp := PF_pos w nu (nu + 2) hj
  rw [prod_scale_p2 w nu j hnu.ne' (by linarith)] at hp
  exact pos_of_mul_pos_right hp (by positivity)

/-- j³ in place of j⁴: false at w = ω, ν = 3, j = 10, p = 1 (check_d.py, part 4). -/
theorem wrong_norm_C_sq_p2 (nu j w p : ℝ) (hnu : 2 < nu) (hj : 2 < j) (hw : w ≠ 0) :
    ‖Cg (M3 (nu + 2) p) w nu id 2 (j : ℂ)‖ ^ 2 * (16 * j ^ 3 * evP (1 / nu) (nu / j) w famP2.Fs)
      = p ^ 2 * nu ^ (2 * 1) * (ev (1 / nu) (nu / j) w famP2.nR ^ 2 + ev (1 / nu) (nu / j) w famP2.nI ^ 2) := by
  have hj0 : (0 : ℝ) < j := by linarith
  have hn0 : nu ≠ 0 := by intro h; linarith
  have hQ := Cg_mul_p2 w nu p hj hw
  rw [PRp2_cast, PIp2_cast] at hQ
  have hN := norm_id hQ
  rw [sq_norm_Pr, prod_scale_p2 w nu j hn0 hj0.ne', PRp2_scale nu j w hn0 hj0.ne',
    PIp2_scale nu j w hn0 hj0.ne'] at hN
  apply mul_left_cancel₀ (pow_ne_zero 6 hj0.ne')
  linear_combination hN

/-- S′ = 104 / 100 in place of S: false at ν = 3, j = 1000000, p = 1, the point of `control_S_p2` (check_d.py, part 4).
-/
theorem wrong_C_p2_le (nu j : ℕ) (p : ℝ) (hnu : 3 ≤ nu) (hjn : 2 * nu ≤ j) :
    ‖Cg (M3 ((nu : ℝ) + 2) p) ω nu id 2 j‖ ≤ 104 / 100 * |p| * (nu : ℝ) / (j : ℝ) ^ 2 := by
  have hnu' : (3 : ℝ) ≤ nu := by exact_mod_cast hnu
  have hjn' : 2 * (nu : ℝ) ≤ j := by exact_mod_cast hjn
  have hj : (2 : ℝ) < j := by linarith
  have hj0 : (0 : ℝ) < j := by linarith
  have hn0 : (0 : ℝ) < nu := by linarith
  have hw : ω ≠ 0 := (lt_of_lt_of_le (by norm_num) Route3Sup.ω_ge).ne'
  rw [show ((j : ℕ) : ℂ) = (((j : ℕ) : ℝ) : ℂ) from (Complex.ofReal_natCast j).symm]
  have hE := evP_pos_p2 nu j ω hn0 hj
  have hsq := norm_C_sq_p2 nu j ω p (by linarith) hj hw
  have hcov := famP2.cover_sound (n := 16) (by norm_num) (by norm_num) famP2_cover (s := 1 / (nu : ℝ))
    (u := (nu : ℝ) / j) (w := ω) (by positivity) (by rw [div_le_iff₀ hn0]; linarith) (by positivity)
    (by rw [div_le_iff₀ hj0]; linarith) (by push_cast; exact Route3Sup.ω_ge) (by push_cast; exact Route3Sup.ω_le)
  have hK : ((famP2.K : ℚ) : ℝ) = 16 * (11776 / 10000) ^ 2 := by
    simp only [famP2]
    push_cast
    ring
  rw [hK] at hcov
  simpa only [pow_one] using bound_of 1 hj0 hE (by norm_num) (by norm_num) hn0.le hsq hcov

/-- 57 × 57 boxes in place of 61 × 61: false, the row 56 of that grid fails `Fam.ok` (check_d.py, part 3). -/
theorem wrong_famP1_cover : famP1.cover 56 (38221 / 10000) (38222 / 10000) = true :=
  cover_of_rows famP1 fun a ha => by
    interval_cases a
    exacts [famP1_row0, famP1_row1, famP1_row2, famP1_row3, famP1_row4, famP1_row5, famP1_row6, famP1_row7, famP1_row8,
      famP1_row9, famP1_row10, famP1_row11, famP1_row12, famP1_row13, famP1_row14, famP1_row15, famP1_row16,
      famP1_row17, famP1_row18, famP1_row19, famP1_row20, famP1_row21, famP1_row22, famP1_row23, famP1_row24,
      famP1_row25, famP1_row26, famP1_row27, famP1_row28, famP1_row29, famP1_row30, famP1_row31, famP1_row32,
      famP1_row33, famP1_row34, famP1_row35, famP1_row36, famP1_row37, famP1_row38, famP1_row39, famP1_row40,
      famP1_row41, famP1_row42, famP1_row43, famP1_row44, famP1_row45, famP1_row46, famP1_row47, famP1_row48,
      famP1_row49, famP1_row50, famP1_row51, famP1_row52, famP1_row53, famP1_row54, famP1_row55, famP1_row56,
      famP1_row57, famP1_row58, famP1_row59, famP1_row60]

/-- the sign of F₂ flipped: false at p = 1 (check_d.py, part 4). -/
theorem wrong_F2_p1 (nu : ℝ) (p : ℂ) : (M3 (nu + 2) p).F2 nu 1 = -(I * p) / 2 := by
  simp only [Inputs.F2, M3, Fin.sum_univ_three, lab, amp, deg]
  simp
  ring_nf
  simp
  ring

/-- the single term's F₂ negated: false at w = ω, ν = 3, J = 10, p = 1 (check_d.py, part 4). -/
theorem wrong_Cg_p1 (w nu : ℝ) (p J : ℂ) :
    Cg (M3 (nu + 2) p) w nu id 1 J = far w nu I I p J + far w nu I I p J + near w nu (-1) (nu + 2) (-1) I p I J
      + far w nu I p I J + near w nu (nu + 2) (-1) (-1) p I I J + far w nu p I I J
      + single w nu (-1) 1 1 (-(I * p) / 2) I J := by
  have hF := F2_p1 nu p
  simp only [Cg, Fin.sum_univ_three, adm_M3, trip_plus, hF]
  simp [M3, lab, amp]
  ring

/-- P_R − iP_I in place of P_R + iP_I: false at w = ω, ν = 3, j = 10, p = 1 (check_d.py, part 4). -/
theorem wrong_Cg_mul_p1 (w nu : ℝ) (p : ℂ) {j : ℝ} (hj : 2 < j) (hnu : 2 < nu) (hw : w ≠ 0) :
    ((64 : ℝ) : ℂ) * (Cg (M3 (nu + 2) p) w nu id 1 (j : ℂ) * Pr w nu (-1) j)
      = p * (PRp1 (j : ℂ) nu w - I * PIp1 (j : ℂ) nu w) := by
  rw [Cg_p1]
  simp only [add_mul, near_mul _ _ _ _ _ _ _ _ hj, far_mul _ _ _ _ _ _ hj,
    single_mul w nu (-1) _ _ hj (by intro h; linarith) hw]
  simp only [NP, T1, al, be, PRp1, PIp1]
  push_cast
  generalize (j : ℂ) = J
  generalize (nu : ℂ) = N
  generalize (w : ℂ) = W
  linear_combination (-4 * J ^ 3 * I ^ 2 * N ^ 2 * p * W ^ 2 - 16 * J ^ 3 * I ^ 2 * N * p * W ^ 2
    - 20 * J ^ 3 * I ^ 2 * p * W ^ 2 - 12 * J ^ 3 * I * N * p * W - 28 * J ^ 3 * I * p * W
    + 4 * J ^ 3 * N ^ 2 * p * W ^ 2 + 16 * J ^ 3 * N * p * W ^ 2 + 20 * J ^ 3 * p * W ^ 2 - 56 * J ^ 3 * p
    - J ^ 2 * I ^ 3 * N ^ 3 * p * W ^ 3 - 3 * J ^ 2 * I ^ 3 * N ^ 2 * p * W ^ 3 - J ^ 2 * I ^ 3 * N * p * W ^ 3
    + 5 * J ^ 2 * I ^ 3 * p * W ^ 3 - 3 * J ^ 2 * I ^ 2 * N ^ 2 * p * W ^ 2 - 4 * J ^ 2 * I ^ 2 * N * p * W ^ 2
    + 23 * J ^ 2 * I ^ 2 * p * W ^ 2 + J ^ 2 * I * N ^ 3 * p * W ^ 3 + 3 * J ^ 2 * I * N ^ 2 * p * W ^ 3
    + J ^ 2 * I * N * p * W ^ 3 - 4 * J ^ 2 * I * N * p * W - 5 * J ^ 2 * I * p * W ^ 3 + 80 * J ^ 2 * I * p * W
    + 3 * J ^ 2 * N ^ 2 * p * W ^ 2 + 4 * J ^ 2 * N * p * W ^ 2 - 23 * J ^ 2 * p * W ^ 2 + 60 * J ^ 2 * p
    + J * I ^ 3 * N ^ 3 * p * W ^ 3 + 5 * J * I ^ 3 * N ^ 2 * p * W ^ 3 + 13 * J * I ^ 3 * N * p * W ^ 3
    - 3 * J * I ^ 3 * p * W ^ 3 + 7 * J * I ^ 2 * N ^ 2 * p * W ^ 2 + 28 * J * I ^ 2 * N * p * W ^ 2
    - 17 * J * I ^ 2 * p * W ^ 2 - J * I * N ^ 3 * p * W ^ 3 - 5 * J * I * N ^ 2 * p * W ^ 3
    - 13 * J * I * N * p * W ^ 3 + 16 * J * I * N * p * W + 3 * J * I * p * W ^ 3 - 40 * J * I * p * W
    - 7 * J * N ^ 2 * p * W ^ 2 - 28 * J * N * p * W ^ 2 + 17 * J * p * W ^ 2 - 4 * J * p - I ^ 4 * N * p * W ^ 4
    + I ^ 4 * p * W ^ 4 - 3 * I ^ 3 * N * p * W ^ 3 + 6 * I ^ 3 * p * W ^ 3 + I ^ 2 * N * p * W ^ 4
    - 2 * I ^ 2 * N * p * W ^ 2 - I ^ 2 * p * W ^ 4 + 11 * I ^ 2 * p * W ^ 2 + 3 * I * N * p * W ^ 3
    - 6 * I * p * W ^ 3 + 6 * I * p * W - N * p * W ^ 4 + 2 * N * p * W ^ 2 + p * W ^ 4 - 11 * p * W ^ 2) * I_sq

/-- P_I on the right: false at j = 3, ν = 1, w = 0, where P_I = 0 ≠ P_R (check_d.py, part 4). -/
theorem wrong_PRp1_cast (j nu w : ℝ) : PRp1 (j : ℂ) (nu : ℂ) (w : ℂ) = ((PIp1 j nu w : ℝ) : ℂ) := by
  simp only [PRp1]
  push_cast
  ring

/-- P_R on the right: false at j = 3, ν = 1, w = 0, where P_I = 0 ≠ P_R (check_d.py, part 4). -/
theorem wrong_PIp1_cast (j nu w : ℝ) : PIp1 (j : ℂ) (nu : ℂ) (w : ℂ) = ((PRp1 j nu w : ℝ) : ℂ) := by
  simp only [PIp1]
  push_cast
  ring

/-- j⁴ in place of j³: false at ν = 2, j = 3, w = 0 (check_d.py, part 4). -/
theorem wrong_PRp1_scale (nu j w : ℝ) (hnu : nu ≠ 0) (hj : j ≠ 0) :
    PRp1 j nu w = j ^ 4 * nu ^ 2 * ev (1 / nu) (nu / j) w famP1.nR := by
  simp only [famP1, ev, PRp1]
  push_cast
  field_simp
  ring

/-- j⁴ in place of j³: false at ν = 2, j = 3, w = 1 (check_d.py, part 4). -/
theorem wrong_PIp1_scale (nu j w : ℝ) (hnu : nu ≠ 0) (hj : j ≠ 0) :
    PIp1 j nu w = j ^ 4 * nu ^ 2 * ev (1 / nu) (nu / j) w famP1.nI := by
  simp only [famP1, ev, PIp1]
  push_cast
  field_simp
  ring

/-- j⁹ in place of j¹⁰: false at w = 0, ν = 1, j = 3 (check_d.py, part 4). -/
theorem wrong_prod_scale_p1 (w nu j : ℝ) (hnu : nu ≠ 0) (hj : j ≠ 0) :
    PF w nu (-1) j = j ^ 9 * evP (1 / nu) (nu / j) w famP1.Fs := by
  simp only [famP1, evP, ev, PF]
  push_cast
  field_simp
  ring

/-- 0 < j in place of 2 < j: false at ν = j = 1, w = 0, where the factor (2j − 2)² + (λw)² vanishes (check_d.py, part
4). -/
theorem wrong_evP_pos_p1 (nu j w : ℝ) (hnu : 0 < nu) (hj : 0 < j) : 0 < evP (1 / nu) (nu / j) w famP1.Fs := by
  have hp := PF_pos w nu (-1) hj
  rw [prod_scale_p1 w nu j hnu.ne' (by linarith)] at hp
  exact pos_of_mul_pos_right hp (by positivity)

/-- j³ in place of j⁴: false at w = ω, ν = 3, j = 10, p = 1 (check_d.py, part 4). -/
theorem wrong_norm_C_sq_p1 (nu j w p : ℝ) (hnu : 2 < nu) (hj : 2 < j) (hw : w ≠ 0) :
    ‖Cg (M3 (nu + 2) p) w nu id 1 (j : ℂ)‖ ^ 2 * (4 * j ^ 3 * evP (1 / nu) (nu / j) w famP1.Fs)
      = p ^ 2 * nu ^ (2 * 2) * (ev (1 / nu) (nu / j) w famP1.nR ^ 2 + ev (1 / nu) (nu / j) w famP1.nI ^ 2) := by
  have hj0 : (0 : ℝ) < j := by linarith
  have hn0 : nu ≠ 0 := by intro h; linarith
  have hQ := Cg_mul_p1 w nu p hj hnu hw
  rw [PRp1_cast, PIp1_cast] at hQ
  have hN := norm_id hQ
  rw [sq_norm_Pr, prod_scale_p1 w nu j hn0 hj0.ne', PRp1_scale nu j w hn0 hj0.ne',
    PIp1_scale nu j w hn0 hj0.ne'] at hN
  apply mul_left_cancel₀ (pow_ne_zero 6 hj0.ne')
  linear_combination hN

/-- S′ = 257 / 100 in place of S: false at ν = 3, j = 1000000, p = 1, the point of `control_S_p1` (check_d.py, part 4).
-/
theorem wrong_C_p1_le (nu j : ℕ) (p : ℝ) (hnu : 3 ≤ nu) (hjn : 2 * nu ≤ j) :
    ‖Cg (M3 ((nu : ℝ) + 2) p) ω nu id 1 j‖ ≤ 257 / 100 * |p| * (nu : ℝ) ^ 2 / (j : ℝ) ^ 2 := by
  have hnu' : (3 : ℝ) ≤ nu := by exact_mod_cast hnu
  have hjn' : 2 * (nu : ℝ) ≤ j := by exact_mod_cast hjn
  have hj : (2 : ℝ) < j := by linarith
  have hj0 : (0 : ℝ) < j := by linarith
  have hn0 : (0 : ℝ) < nu := by linarith
  have hw : ω ≠ 0 := (lt_of_lt_of_le (by norm_num) Route3Sup.ω_ge).ne'
  rw [show ((j : ℕ) : ℂ) = (((j : ℕ) : ℝ) : ℂ) from (Complex.ofReal_natCast j).symm]
  have hE := evP_pos_p1 nu j ω hn0 hj
  have hsq := norm_C_sq_p1 nu j ω p (by linarith) hj hw
  have hcov := famP1.cover_sound (n := 60) (by norm_num) (by norm_num) famP1_cover (s := 1 / (nu : ℝ))
    (u := (nu : ℝ) / j) (w := ω) (by positivity) (by rw [div_le_iff₀ hn0]; linarith) (by positivity)
    (by rw [div_le_iff₀ hj0]; linarith) (by push_cast; exact Route3Sup.ω_ge) (by push_cast; exact Route3Sup.ω_le)
  have hK : ((famP1.K : ℚ) : ℝ) = 4 * (26324 / 10000) ^ 2 := by
    simp only [famP1]
    push_cast
    ring
  rw [hK] at hcov
  exact bound_of 2 hj0 hE (by norm_num) (by norm_num) hn0.le hsq hcov

/-- S′ at one index: false at i = 1 (the family p1), ν = 3, j = 10⁶, p = 1 (check_d.py, part 4). -/
theorem wrong_hC_plus_all (nu j : ℕ) (p : ℝ) (hnu : 3 ≤ nu) (hjn : 2 * nu ≤ j) :
    ∀ i, ‖![Cg (M3 ((nu : ℝ) + 2) p) ω nu id 2 j, Cg (M3 ((nu : ℝ) + 2) p) ω nu id 1 j] i‖
      ≤ ![11776 / 10000, 257 / 100] i * |p| * (nu : ℝ) ^ ![1, 2] i / (j : ℝ) ^ 2 := by
  intro i
  fin_cases i
  · simpa using C_p2_le nu j p hnu hjn
  · simpa using C_p1_le nu j p hnu hjn

/-- p in place of |p|: false at ν = 3, j = 10, p = −1, where the right side is negative (check_d.py, part 4). -/
theorem wrong_tail_split_plus_WC (nu j : ℕ) (p : ℝ) (hnu : 3 ≤ nu) (hj : 10 ≤ j) (hjn : 2 * nu ≤ j) :
    ‖dR (M3 ((nu : ℝ) + 2) p) ω nu j‖ ≤ 4766110 * p * nu / (j : ℝ) ^ 2 :=
  Route3W.tail_split_plus_W nu j p hnu hj hjn (hC_plus_all nu j p hnu hjn)

end

end DSS.Route3SupPlus
