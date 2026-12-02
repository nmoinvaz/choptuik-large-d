import DSS.Route3SupG

/-!
# P6 route 3: §10.2's sups for μ = ν (notes/P6_route3.md §10.2; #1135)

The families of `hC` in `Route3W.tail_split_zero_W` for the inputs `M3 μ p`, by the method of `Route3Sup.lean` with
the lemmas of `Route3SupG.lean`: z1 (k = 1, λ = −1, d = 2, S = 1.0454) and z0 (k = 0, λ = 1, d = 2, S = 0.953). The
family k = 2 (λ = ν) is `Route3Sup.C_zero_nu_le`. For each family X:
1. `Cg_X` expands the coefficient into its triples' near-end and far-end terms and the single term, and `Cg_mul_X`
   gives K₀·C·Pr = p(P_R + iP_I) with real polynomials P_R, P_I (i² = −1).
2. `norm_C_sq_X`: ‖C‖²·c₀j⁴∏F = p²ν^{2d}(n_R² + n_I²) in s = 1/ν and u = ν/j.
3. `famX_cover`: n_R² + n_I² ≤ c₀S²∏F on (n + 1)² boxes with ω ∈ [3.8221, 3.8222], one theorem per row of boxes
   (`famX_rowA`, by `decide +kernel`) joined by `cover_of_rows`.
4. `C_X_le`: ‖C‖ ≤ S|p|ν^d/j² for every natural ν ≥ 3 and j ≥ 2ν.

`hC_zero_all` assembles `hC`, and `tail_split_zero_WC` is §10's tail bound for μ = ν with `hW` and `hC` proved.
-/

namespace DSS.Route3SupZero

open Complex Finset DSS.Route3 DSS.Route3Split DSS.Route3Interior DSS.Route3Sup DSS.Route3SupG
open DSS.Route3Cancel (near far single r0 r1 r2 T1 Inputs A al be facts A_sub1 A_sub2)

/-! ## The family z1: λ = −1, d = 2, S = 1.0454 -/

/-- n_R, n_I and the factors F_c of the family z1, with K = 4·S². -/
def famZ1 : Fam where
  nR := [(1, 5, 3, 4), (-11, 5, 3, 2), (-1, 4, 3, 4), (2, 4, 3, 2), (33, 4, 2, 2), (-4, 4, 2, 0), (-12, 3, 2, 2),
    (-23, 3, 1, 2), (60, 3, 1, 0), (-7, 2, 2, 2), (4, 2, 1, 2), (4, 2, 0, 2), (-56, 2, 0, 0), (3, 1, 1, 2),
    (4, 0, 0, 2)]
  nI := [(-6, 5, 3, 3), (6, 5, 3, 1), (3, 4, 3, 3), (7, 4, 2, 3), (-40, 4, 2, 1), (-5, 3, 2, 3), (16, 3, 2, 1),
    (-1, 3, 1, 3), (80, 3, 1, 1), (-1, 2, 2, 3), (1, 2, 1, 3), (-4, 2, 1, 1), (-28, 2, 0, 1), (-1, 1, 2, 3),
    (-1, 1, 1, 3), (-12, 1, 0, 1), (1, 0, 1, 3)]
  Fs := [[(1, 2, 2, 0), (4, 1, 1, 0), (1, 0, 2, 2), (4, 0, 0, 0)], [(4, 2, 2, 0), (8, 1, 1, 0), (1, 0, 2, 2),
    (4, 0, 0, 0)], [(1, 2, 2, 2), (1, 2, 2, 0), (-4, 1, 1, 0), (4, 0, 0, 0)], [(1, 2, 2, 2),
    (4, 0, 0, 0)], [(1, 2, 2, 2), (4, 2, 2, 0), (-8, 1, 1, 0), (4, 0, 0, 0)]]
  K := 4 * (10454 / 10000) ^ 2

theorem famZ1_row0 : rowOk famZ1 32 (38221 / 10000) (38222 / 10000) 0 = true := by decide +kernel
theorem famZ1_row1 : rowOk famZ1 32 (38221 / 10000) (38222 / 10000) 1 = true := by decide +kernel
theorem famZ1_row2 : rowOk famZ1 32 (38221 / 10000) (38222 / 10000) 2 = true := by decide +kernel
theorem famZ1_row3 : rowOk famZ1 32 (38221 / 10000) (38222 / 10000) 3 = true := by decide +kernel
theorem famZ1_row4 : rowOk famZ1 32 (38221 / 10000) (38222 / 10000) 4 = true := by decide +kernel
theorem famZ1_row5 : rowOk famZ1 32 (38221 / 10000) (38222 / 10000) 5 = true := by decide +kernel
theorem famZ1_row6 : rowOk famZ1 32 (38221 / 10000) (38222 / 10000) 6 = true := by decide +kernel
theorem famZ1_row7 : rowOk famZ1 32 (38221 / 10000) (38222 / 10000) 7 = true := by decide +kernel
theorem famZ1_row8 : rowOk famZ1 32 (38221 / 10000) (38222 / 10000) 8 = true := by decide +kernel
theorem famZ1_row9 : rowOk famZ1 32 (38221 / 10000) (38222 / 10000) 9 = true := by decide +kernel
theorem famZ1_row10 : rowOk famZ1 32 (38221 / 10000) (38222 / 10000) 10 = true := by decide +kernel
theorem famZ1_row11 : rowOk famZ1 32 (38221 / 10000) (38222 / 10000) 11 = true := by decide +kernel
theorem famZ1_row12 : rowOk famZ1 32 (38221 / 10000) (38222 / 10000) 12 = true := by decide +kernel
theorem famZ1_row13 : rowOk famZ1 32 (38221 / 10000) (38222 / 10000) 13 = true := by decide +kernel
theorem famZ1_row14 : rowOk famZ1 32 (38221 / 10000) (38222 / 10000) 14 = true := by decide +kernel
theorem famZ1_row15 : rowOk famZ1 32 (38221 / 10000) (38222 / 10000) 15 = true := by decide +kernel
theorem famZ1_row16 : rowOk famZ1 32 (38221 / 10000) (38222 / 10000) 16 = true := by decide +kernel
theorem famZ1_row17 : rowOk famZ1 32 (38221 / 10000) (38222 / 10000) 17 = true := by decide +kernel
theorem famZ1_row18 : rowOk famZ1 32 (38221 / 10000) (38222 / 10000) 18 = true := by decide +kernel
theorem famZ1_row19 : rowOk famZ1 32 (38221 / 10000) (38222 / 10000) 19 = true := by decide +kernel
theorem famZ1_row20 : rowOk famZ1 32 (38221 / 10000) (38222 / 10000) 20 = true := by decide +kernel
theorem famZ1_row21 : rowOk famZ1 32 (38221 / 10000) (38222 / 10000) 21 = true := by decide +kernel
theorem famZ1_row22 : rowOk famZ1 32 (38221 / 10000) (38222 / 10000) 22 = true := by decide +kernel
theorem famZ1_row23 : rowOk famZ1 32 (38221 / 10000) (38222 / 10000) 23 = true := by decide +kernel
theorem famZ1_row24 : rowOk famZ1 32 (38221 / 10000) (38222 / 10000) 24 = true := by decide +kernel
theorem famZ1_row25 : rowOk famZ1 32 (38221 / 10000) (38222 / 10000) 25 = true := by decide +kernel
theorem famZ1_row26 : rowOk famZ1 32 (38221 / 10000) (38222 / 10000) 26 = true := by decide +kernel
theorem famZ1_row27 : rowOk famZ1 32 (38221 / 10000) (38222 / 10000) 27 = true := by decide +kernel
theorem famZ1_row28 : rowOk famZ1 32 (38221 / 10000) (38222 / 10000) 28 = true := by decide +kernel
theorem famZ1_row29 : rowOk famZ1 32 (38221 / 10000) (38222 / 10000) 29 = true := by decide +kernel
theorem famZ1_row30 : rowOk famZ1 32 (38221 / 10000) (38222 / 10000) 30 = true := by decide +kernel
theorem famZ1_row31 : rowOk famZ1 32 (38221 / 10000) (38222 / 10000) 31 = true := by decide +kernel
theorem famZ1_row32 : rowOk famZ1 32 (38221 / 10000) (38222 / 10000) 32 = true := by decide +kernel

/-- The 33 × 33 boxes pass, row by row in the kernel. -/
theorem famZ1_cover : famZ1.cover 32 (38221 / 10000) (38222 / 10000) = true :=
  cover_of_rows famZ1 fun a ha => by
    interval_cases a
    exacts [famZ1_row0, famZ1_row1, famZ1_row2, famZ1_row3, famZ1_row4, famZ1_row5, famZ1_row6, famZ1_row7, famZ1_row8,
      famZ1_row9, famZ1_row10, famZ1_row11, famZ1_row12, famZ1_row13, famZ1_row14, famZ1_row15, famZ1_row16,
      famZ1_row17, famZ1_row18, famZ1_row19, famZ1_row20, famZ1_row21, famZ1_row22, famZ1_row23, famZ1_row24,
      famZ1_row25, famZ1_row26, famZ1_row27, famZ1_row28, famZ1_row29, famZ1_row30, famZ1_row31, famZ1_row32]

noncomputable section

theorem F2_z1 (nu : ℝ) (p : ℂ) : (M3 nu p).F2 nu 1 = -(I * p) / 2 := by
  simp only [Inputs.F2, M3, Fin.sum_univ_three, lab, amp, deg]
  simp
  ring_nf
  norm_num
  ring

/-- The terms of the family z1, by triple (p, q, r):
far(0, 1, 2), far(1, 0, 2), near(0, 2, 1), far(1, 2, 0), near(2, 0, 1), far(2, 1, 0), and the single term. -/
theorem Cg_z1 (w nu : ℝ) (p J : ℂ) :
    Cg (M3 nu p) w nu id 1 J = far w nu (-I) I p J + far w nu I (-I) p J + near w nu 1 nu (-1) (-I) p I J
      + far w nu I p (-I) J + near w nu nu 1 (-1) p (-I) I J + far w nu p I (-I) J
      + single w nu (-1) 1 1 (-(I * p) / 2) I J := by
  have hF := F2_z1 nu p
  simp only [Cg, Fin.sum_univ_three, adm_M3, trip_zero, hF]
  simp [M3, lab, amp]
  ring

/-- P_R, the real part of 64·C·Pr/p for the family z1. -/
def PRz1 {R : Type*} [CommRing R] (j nu w : R) : R :=
    4 * j ^ 3 * nu ^ 2 * w ^ 2 + 4 * j ^ 3 * w ^ 2 - 56 * j ^ 3 + 3 * j ^ 2 * nu ^ 2 * w ^ 2 + 4 * j ^ 2 * nu * w ^ 2
      - 23 * j ^ 2 * w ^ 2 + 60 * j ^ 2 - 7 * j * nu ^ 2 * w ^ 2 - 12 * j * nu * w ^ 2 + 33 * j * w ^ 2 - 4 * j
      - nu * w ^ 4 + 2 * nu * w ^ 2 + w ^ 4 - 11 * w ^ 2

/-- P_I, the imaginary part of 64·C·Pr/p for the family z1. -/
def PIz1 {R : Type*} [CommRing R] (j nu w : R) : R :=
    -12 * j ^ 3 * nu * w - 28 * j ^ 3 * w + j ^ 2 * nu ^ 3 * w ^ 3 - j ^ 2 * nu ^ 2 * w ^ 3 + j ^ 2 * nu * w ^ 3
      - 4 * j ^ 2 * nu * w - j ^ 2 * w ^ 3 + 80 * j ^ 2 * w - j * nu ^ 3 * w ^ 3 - j * nu ^ 2 * w ^ 3
      - 5 * j * nu * w ^ 3 + 16 * j * nu * w + 7 * j * w ^ 3 - 40 * j * w + 3 * nu * w ^ 3 - 6 * w ^ 3 + 6 * w

/-- **64·C·Pr = p(P_R + iP_I)** for the family z1, for real j > 2, ν > 2 and ω ≠ 0. -/
theorem Cg_mul_z1 (w nu : ℝ) (p : ℂ) {j : ℝ} (hj : 2 < j) (hnu : 2 < nu) (hw : w ≠ 0) :
    ((64 : ℝ) : ℂ) * (Cg (M3 nu p) w nu id 1 (j : ℂ) * Pr w nu (-1) j)
      = p * (PRz1 (j : ℂ) nu w + I * PIz1 (j : ℂ) nu w) := by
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

theorem PRz1_cast (j nu w : ℝ) : PRz1 (j : ℂ) (nu : ℂ) (w : ℂ) = ((PRz1 j nu w : ℝ) : ℂ) := by
  simp only [PRz1]
  push_cast
  ring

theorem PIz1_cast (j nu w : ℝ) : PIz1 (j : ℂ) (nu : ℂ) (w : ℂ) = ((PIz1 j nu w : ℝ) : ℂ) := by
  simp only [PIz1]
  push_cast
  ring

theorem PRz1_scale (nu j w : ℝ) (hnu : nu ≠ 0) (hj : j ≠ 0) :
    PRz1 j nu w = j ^ 3 * nu ^ 2 * ev (1 / nu) (nu / j) w famZ1.nR := by
  simp only [famZ1, ev, PRz1]
  push_cast
  field_simp
  ring

theorem PIz1_scale (nu j w : ℝ) (hnu : nu ≠ 0) (hj : j ≠ 0) :
    PIz1 j nu w = j ^ 3 * nu ^ 2 * ev (1 / nu) (nu / j) w famZ1.nI := by
  simp only [famZ1, ev, PIz1]
  push_cast
  field_simp
  ring

theorem prod_scale_z1 (w nu j : ℝ) (hnu : nu ≠ 0) (hj : j ≠ 0) :
    PF w nu (-1) j = j ^ 10 * evP (1 / nu) (nu / j) w famZ1.Fs := by
  simp only [famZ1, evP, ev, PF]
  push_cast
  field_simp
  ring

theorem evP_pos_z1 (nu j w : ℝ) (hnu : 0 < nu) (hj : 2 < j) : 0 < evP (1 / nu) (nu / j) w famZ1.Fs := by
  have hp := PF_pos w nu (-1) hj
  rw [prod_scale_z1 w nu j hnu.ne' (by linarith)] at hp
  exact pos_of_mul_pos_right hp (by positivity)

/-- ‖C‖²·4j⁴∏F = p²ν^4(n_R² + n_I²) at s = 1/ν, u = ν/j for the family z1. -/
theorem norm_C_sq_z1 (nu j w p : ℝ) (hnu : 2 < nu) (hj : 2 < j) (hw : w ≠ 0) :
    ‖Cg (M3 nu p) w nu id 1 (j : ℂ)‖ ^ 2 * (4 * j ^ 4 * evP (1 / nu) (nu / j) w famZ1.Fs)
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

/-- **§10.2's sup for the family z1 of μ = ν:** j²‖C‖ ≤ 10454/10000·|p|ν^2 for every natural ν ≥ 3 and j ≥ 2ν. -/
theorem C_z1_le (nu j : ℕ) (p : ℝ) (hnu : 3 ≤ nu) (hjn : 2 * nu ≤ j) :
    ‖Cg (M3 (nu : ℝ) p) ω nu id 1 j‖ ≤ 10454 / 10000 * |p| * (nu : ℝ) ^ 2 / (j : ℝ) ^ 2 := by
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

end

/-! ## The family z0: λ = 1, d = 2, S = 0.953 -/

/-- n_R, n_I and the factors F_c of the family z0, with K = 4·S². -/
def famZ0 : Fam where
  nR := [(1, 5, 3, 4), (-11, 5, 3, 2), (1, 4, 3, 4), (-2, 4, 3, 2), (33, 4, 2, 2), (-4, 4, 2, 0), (12, 3, 2, 2),
    (-23, 3, 1, 2), (60, 3, 1, 0), (-7, 2, 2, 2), (-4, 2, 1, 2), (4, 2, 0, 2), (-56, 2, 0, 0), (3, 1, 1, 2),
    (4, 0, 0, 2)]
  nI := [(6, 5, 3, 3), (-6, 5, 3, 1), (3, 4, 3, 3), (-7, 4, 2, 3), (40, 4, 2, 1), (-5, 3, 2, 3), (16, 3, 2, 1),
    (1, 3, 1, 3), (-80, 3, 1, 1), (1, 2, 2, 3), (1, 2, 1, 3), (-4, 2, 1, 1), (28, 2, 0, 1), (-1, 1, 2, 3),
    (1, 1, 1, 3), (-12, 1, 0, 1), (1, 0, 1, 3)]
  Fs := [[(1, 2, 2, 0), (4, 1, 1, 0), (1, 0, 2, 2), (4, 0, 0, 0)], [(4, 2, 2, 0), (8, 1, 1, 0), (1, 0, 2, 2),
    (4, 0, 0, 0)], [(1, 2, 2, 2), (1, 2, 2, 0), (-4, 1, 1, 0), (4, 0, 0, 0)], [(1, 2, 2, 2),
    (4, 0, 0, 0)], [(1, 2, 2, 2), (4, 2, 2, 0), (-8, 1, 1, 0), (4, 0, 0, 0)]]
  K := 4 * (95300 / 100000) ^ 2

theorem famZ0_row0 : rowOk famZ0 20 (38221 / 10000) (38222 / 10000) 0 = true := by decide +kernel
theorem famZ0_row1 : rowOk famZ0 20 (38221 / 10000) (38222 / 10000) 1 = true := by decide +kernel
theorem famZ0_row2 : rowOk famZ0 20 (38221 / 10000) (38222 / 10000) 2 = true := by decide +kernel
theorem famZ0_row3 : rowOk famZ0 20 (38221 / 10000) (38222 / 10000) 3 = true := by decide +kernel
theorem famZ0_row4 : rowOk famZ0 20 (38221 / 10000) (38222 / 10000) 4 = true := by decide +kernel
theorem famZ0_row5 : rowOk famZ0 20 (38221 / 10000) (38222 / 10000) 5 = true := by decide +kernel
theorem famZ0_row6 : rowOk famZ0 20 (38221 / 10000) (38222 / 10000) 6 = true := by decide +kernel
theorem famZ0_row7 : rowOk famZ0 20 (38221 / 10000) (38222 / 10000) 7 = true := by decide +kernel
theorem famZ0_row8 : rowOk famZ0 20 (38221 / 10000) (38222 / 10000) 8 = true := by decide +kernel
theorem famZ0_row9 : rowOk famZ0 20 (38221 / 10000) (38222 / 10000) 9 = true := by decide +kernel
theorem famZ0_row10 : rowOk famZ0 20 (38221 / 10000) (38222 / 10000) 10 = true := by decide +kernel
theorem famZ0_row11 : rowOk famZ0 20 (38221 / 10000) (38222 / 10000) 11 = true := by decide +kernel
theorem famZ0_row12 : rowOk famZ0 20 (38221 / 10000) (38222 / 10000) 12 = true := by decide +kernel
theorem famZ0_row13 : rowOk famZ0 20 (38221 / 10000) (38222 / 10000) 13 = true := by decide +kernel
theorem famZ0_row14 : rowOk famZ0 20 (38221 / 10000) (38222 / 10000) 14 = true := by decide +kernel
theorem famZ0_row15 : rowOk famZ0 20 (38221 / 10000) (38222 / 10000) 15 = true := by decide +kernel
theorem famZ0_row16 : rowOk famZ0 20 (38221 / 10000) (38222 / 10000) 16 = true := by decide +kernel
theorem famZ0_row17 : rowOk famZ0 20 (38221 / 10000) (38222 / 10000) 17 = true := by decide +kernel
theorem famZ0_row18 : rowOk famZ0 20 (38221 / 10000) (38222 / 10000) 18 = true := by decide +kernel
theorem famZ0_row19 : rowOk famZ0 20 (38221 / 10000) (38222 / 10000) 19 = true := by decide +kernel
theorem famZ0_row20 : rowOk famZ0 20 (38221 / 10000) (38222 / 10000) 20 = true := by decide +kernel

/-- The 21 × 21 boxes pass, row by row in the kernel. -/
theorem famZ0_cover : famZ0.cover 20 (38221 / 10000) (38222 / 10000) = true :=
  cover_of_rows famZ0 fun a ha => by
    interval_cases a
    exacts [famZ0_row0, famZ0_row1, famZ0_row2, famZ0_row3, famZ0_row4, famZ0_row5, famZ0_row6, famZ0_row7, famZ0_row8,
      famZ0_row9, famZ0_row10, famZ0_row11, famZ0_row12, famZ0_row13, famZ0_row14, famZ0_row15, famZ0_row16,
      famZ0_row17, famZ0_row18, famZ0_row19, famZ0_row20]

noncomputable section

theorem F2_z0 (nu : ℝ) (p : ℂ) : (M3 nu p).F2 nu 0 = I * p / 2 := by
  simp only [Inputs.F2, M3, Fin.sum_univ_three, lab, amp, deg]
  simp
  ring_nf
  norm_num
  ring

/-- The terms of the family z0, by triple (p, q, r):
far(0, 1, 2), far(1, 0, 2), far(0, 2, 1), near(1, 2, 0), far(2, 0, 1), near(2, 1, 0), and the single term. -/
theorem Cg_z0 (w nu : ℝ) (p J : ℂ) :
    Cg (M3 nu p) w nu id 0 J = far w nu (-I) I p J + far w nu I (-I) p J + far w nu (-I) p I J
      + near w nu (-1) nu 1 I p (-I) J + far w nu p (-I) I J + near w nu nu (-1) 1 p I (-I) J
      + single w nu 1 1 1 (I * p / 2) (-I) J := by
  have hF := F2_z0 nu p
  simp only [Cg, Fin.sum_univ_three, adm_M3, trip_zero, hF]
  simp [M3, lab, amp]
  ring

/-- P_R, the real part of 64·C·Pr/p for the family z0. -/
def PRz0 {R : Type*} [CommRing R] (j nu w : R) : R :=
    4 * j ^ 3 * nu ^ 2 * w ^ 2 + 4 * j ^ 3 * w ^ 2 - 56 * j ^ 3 + 3 * j ^ 2 * nu ^ 2 * w ^ 2 - 4 * j ^ 2 * nu * w ^ 2
      - 23 * j ^ 2 * w ^ 2 + 60 * j ^ 2 - 7 * j * nu ^ 2 * w ^ 2 + 12 * j * nu * w ^ 2 + 33 * j * w ^ 2 - 4 * j
      + nu * w ^ 4 - 2 * nu * w ^ 2 + w ^ 4 - 11 * w ^ 2

/-- P_I, the imaginary part of 64·C·Pr/p for the family z0. -/
def PIz0 {R : Type*} [CommRing R] (j nu w : R) : R :=
    -12 * j ^ 3 * nu * w + 28 * j ^ 3 * w + j ^ 2 * nu ^ 3 * w ^ 3 + j ^ 2 * nu ^ 2 * w ^ 3 + j ^ 2 * nu * w ^ 3
      - 4 * j ^ 2 * nu * w + j ^ 2 * w ^ 3 - 80 * j ^ 2 * w - j * nu ^ 3 * w ^ 3 + j * nu ^ 2 * w ^ 3
      - 5 * j * nu * w ^ 3 + 16 * j * nu * w - 7 * j * w ^ 3 + 40 * j * w + 3 * nu * w ^ 3 + 6 * w ^ 3 - 6 * w

/-- **64·C·Pr = p(P_R + iP_I)** for the family z0, for real j > 2, ν > 2 and ω ≠ 0. -/
theorem Cg_mul_z0 (w nu : ℝ) (p : ℂ) {j : ℝ} (hj : 2 < j) (hnu : 2 < nu) (hw : w ≠ 0) :
    ((64 : ℝ) : ℂ) * (Cg (M3 nu p) w nu id 0 (j : ℂ) * Pr w nu 1 j)
      = p * (PRz0 (j : ℂ) nu w + I * PIz0 (j : ℂ) nu w) := by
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

theorem PRz0_cast (j nu w : ℝ) : PRz0 (j : ℂ) (nu : ℂ) (w : ℂ) = ((PRz0 j nu w : ℝ) : ℂ) := by
  simp only [PRz0]
  push_cast
  ring

theorem PIz0_cast (j nu w : ℝ) : PIz0 (j : ℂ) (nu : ℂ) (w : ℂ) = ((PIz0 j nu w : ℝ) : ℂ) := by
  simp only [PIz0]
  push_cast
  ring

theorem PRz0_scale (nu j w : ℝ) (hnu : nu ≠ 0) (hj : j ≠ 0) :
    PRz0 j nu w = j ^ 3 * nu ^ 2 * ev (1 / nu) (nu / j) w famZ0.nR := by
  simp only [famZ0, ev, PRz0]
  push_cast
  field_simp
  ring

theorem PIz0_scale (nu j w : ℝ) (hnu : nu ≠ 0) (hj : j ≠ 0) :
    PIz0 j nu w = j ^ 3 * nu ^ 2 * ev (1 / nu) (nu / j) w famZ0.nI := by
  simp only [famZ0, ev, PIz0]
  push_cast
  field_simp
  ring

theorem prod_scale_z0 (w nu j : ℝ) (hnu : nu ≠ 0) (hj : j ≠ 0) :
    PF w nu 1 j = j ^ 10 * evP (1 / nu) (nu / j) w famZ0.Fs := by
  simp only [famZ0, evP, ev, PF]
  push_cast
  field_simp
  ring

theorem evP_pos_z0 (nu j w : ℝ) (hnu : 0 < nu) (hj : 2 < j) : 0 < evP (1 / nu) (nu / j) w famZ0.Fs := by
  have hp := PF_pos w nu 1 hj
  rw [prod_scale_z0 w nu j hnu.ne' (by linarith)] at hp
  exact pos_of_mul_pos_right hp (by positivity)

/-- ‖C‖²·4j⁴∏F = p²ν^4(n_R² + n_I²) at s = 1/ν, u = ν/j for the family z0. -/
theorem norm_C_sq_z0 (nu j w p : ℝ) (hnu : 2 < nu) (hj : 2 < j) (hw : w ≠ 0) :
    ‖Cg (M3 nu p) w nu id 0 (j : ℂ)‖ ^ 2 * (4 * j ^ 4 * evP (1 / nu) (nu / j) w famZ0.Fs)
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

/-- **§10.2's sup for the family z0 of μ = ν:** j²‖C‖ ≤ 95300/100000·|p|ν^2 for every natural ν ≥ 3 and j ≥ 2ν. -/
theorem C_z0_le (nu j : ℕ) (p : ℝ) (hnu : 3 ≤ nu) (hjn : 2 * nu ≤ j) :
    ‖Cg (M3 (nu : ℝ) p) ω nu id 0 j‖ ≤ 95300 / 100000 * |p| * (nu : ℝ) ^ 2 / (j : ℝ) ^ 2 := by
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

end

noncomputable section

/-! ## §10's tail bound for μ = ν with `hW` and `hC` proved -/

/-- `hC` of `tail_split_zero_W`: the sups of its families. -/
theorem hC_zero_all (nu j : ℕ) (p : ℝ) (hnu : 3 ≤ nu) (hjn : 2 * nu ≤ j) :
    ∀ i, ‖![Cg (M3 (nu : ℝ) p) ω nu id 2 j, Cg (M3 (nu : ℝ) p) ω nu id 1 j, Cg (M3 (nu : ℝ) p) ω nu id 0 j] i‖
      ≤ ![11028 / 10000, 10454 / 10000, 95300 / 100000] i * |p| * (nu : ℝ) ^ ![1, 2, 2] i / (j : ℝ) ^ 2 := by
  intro i
  fin_cases i
  · simpa using Route3Sup.C_zero_nu_le nu j p hnu hjn
  · simpa using C_z1_le nu j p hnu hjn
  · simpa using C_z0_le nu j p hnu hjn

/-- **§10's tail bound for μ = ν:** |ΔR_j/K_ν| ≤ 56.8735|p|ν/j² for every natural ν ≥ 3 and j ≥ max(2ν, 10). -/
theorem tail_split_zero_WC (nu j : ℕ) (p : ℝ) (hnu : 3 ≤ nu) (hj : 10 ≤ j) (hjn : 2 * nu ≤ j) :
    ‖dR (M3 (nu : ℝ) p) ω nu j‖ ≤ 568735 / 10000 * |p| * nu / (j : ℝ) ^ 2 :=
  Route3W.tail_split_zero_W nu j p hnu hj hjn (hC_zero_all nu j p hnu hjn)

end

end DSS.Route3SupZero
