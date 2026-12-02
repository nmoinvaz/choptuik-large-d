import DSS.Route3SupG

/-!
# P6 route 3: §10.2's sups for μ = ν − 2 (notes/P6_route3.md §10.2; #1135)

The families of `hC` in `Route3W.tail_split_minus_W` for the inputs `M3 μ p`, by the method of `Route3Sup.lean` with
the lemmas of `Route3SupG.lean`: m2 (k = 2, λ = ν − 2, d = 1, S = 0.56383) and m0 (k = 0, λ = 1, d = 2, S = 0.92291).
For each family X:
1. `Cg_X` expands the coefficient into its triples' near-end and far-end terms and the single term, and `Cg_mul_X`
   gives K₀·C·Pr = p(P_R + iP_I) with real polynomials P_R, P_I (i² = −1).
2. `norm_C_sq_X`: ‖C‖²·c₀j⁴∏F = p²ν^{2d}(n_R² + n_I²) in s = 1/ν and u = ν/j.
3. `famX_cover`: n_R² + n_I² ≤ c₀S²∏F on (n + 1)² boxes with ω ∈ [3.8221, 3.8222], one theorem per row of boxes
   (`famX_rowA`, by `decide +kernel`) joined by `cover_of_rows`.
4. `C_X_le`: ‖C‖ ≤ S|p|ν^d/j² for every natural ν ≥ 3 and j ≥ 2ν.

`hC_minus_all` assembles `hC`, and `tail_split_minus_WC` is §10's tail bound for μ = ν − 2 with `hW` and `hC` proved.
-/

namespace DSS.Route3SupMinus

open Complex Finset DSS.Route3 DSS.Route3Split DSS.Route3Interior DSS.Route3Sup DSS.Route3SupG
open DSS.Route3Cancel (near far single r0 r1 r2 T1 Inputs A al be facts A_sub1 A_sub2)

/-! ## The family m2: λ = ν − 2, d = 1, S = 0.56383 -/

/-- n_R, n_I and the factors F_c of the family m2, with K = 16·S². -/
def famM2 : Fam where
  nR := [(-16, 4, 3, 4), (44, 4, 3, 2), (40, 3, 3, 4), (-48, 3, 3, 2), (-140, 3, 2, 2), (4, 3, 2, 0), (-36, 2, 3, 4),
    (13, 2, 3, 2), (172, 2, 2, 2), (92, 2, 1, 2), (-60, 2, 1, 0), (14, 1, 3, 4), (-46, 1, 2, 2), (-100, 1, 1, 2),
    (-8, 1, 0, 2), (56, 1, 0, 0), (-2, 0, 3, 4), (24, 0, 1, 2)]
  nI := [(48, 4, 3, 3), (-12, 4, 3, 1), (-84, 3, 3, 3), (6, 3, 3, 1), (-60, 3, 2, 3), (80, 3, 2, 1), (48, 2, 3, 3),
    (112, 2, 2, 3), (-56, 2, 2, 1), (4, 2, 1, 3), (-160, 2, 1, 1), (-9, 1, 3, 3), (-64, 1, 2, 3), (-4, 1, 1, 3),
    (84, 1, 1, 1), (56, 1, 0, 1), (12, 0, 2, 3), (-16, 0, 0, 1)]
  Fs := [[(1, 2, 2, 0), (4, 1, 1, 0), (1, 0, 2, 2), (4, 0, 0, 0)], [(4, 2, 2, 0), (8, 1, 1, 0), (1, 0, 2, 2),
    (4, 0, 0, 0)], [(4, 2, 2, 2), (1, 2, 2, 0), (-4, 1, 2, 2), (-4, 1, 1, 0), (1, 0, 2, 2),
    (4, 0, 0, 0)], [(4, 2, 2, 2), (-4, 1, 2, 2), (1, 0, 2, 2), (4, 0, 0, 0)], [(4, 2, 2, 2), (4, 2, 2, 0),
    (-4, 1, 2, 2), (-8, 1, 1, 0), (1, 0, 2, 2), (4, 0, 0, 0)]]
  K := 16 * (56383 / 100000) ^ 2

theorem famM2_row0 : rowOk famM2 28 (38221 / 10000) (38222 / 10000) 0 = true := by decide +kernel
theorem famM2_row1 : rowOk famM2 28 (38221 / 10000) (38222 / 10000) 1 = true := by decide +kernel
theorem famM2_row2 : rowOk famM2 28 (38221 / 10000) (38222 / 10000) 2 = true := by decide +kernel
theorem famM2_row3 : rowOk famM2 28 (38221 / 10000) (38222 / 10000) 3 = true := by decide +kernel
theorem famM2_row4 : rowOk famM2 28 (38221 / 10000) (38222 / 10000) 4 = true := by decide +kernel
theorem famM2_row5 : rowOk famM2 28 (38221 / 10000) (38222 / 10000) 5 = true := by decide +kernel
theorem famM2_row6 : rowOk famM2 28 (38221 / 10000) (38222 / 10000) 6 = true := by decide +kernel
theorem famM2_row7 : rowOk famM2 28 (38221 / 10000) (38222 / 10000) 7 = true := by decide +kernel
theorem famM2_row8 : rowOk famM2 28 (38221 / 10000) (38222 / 10000) 8 = true := by decide +kernel
theorem famM2_row9 : rowOk famM2 28 (38221 / 10000) (38222 / 10000) 9 = true := by decide +kernel
theorem famM2_row10 : rowOk famM2 28 (38221 / 10000) (38222 / 10000) 10 = true := by decide +kernel
theorem famM2_row11 : rowOk famM2 28 (38221 / 10000) (38222 / 10000) 11 = true := by decide +kernel
theorem famM2_row12 : rowOk famM2 28 (38221 / 10000) (38222 / 10000) 12 = true := by decide +kernel
theorem famM2_row13 : rowOk famM2 28 (38221 / 10000) (38222 / 10000) 13 = true := by decide +kernel
theorem famM2_row14 : rowOk famM2 28 (38221 / 10000) (38222 / 10000) 14 = true := by decide +kernel
theorem famM2_row15 : rowOk famM2 28 (38221 / 10000) (38222 / 10000) 15 = true := by decide +kernel
theorem famM2_row16 : rowOk famM2 28 (38221 / 10000) (38222 / 10000) 16 = true := by decide +kernel
theorem famM2_row17 : rowOk famM2 28 (38221 / 10000) (38222 / 10000) 17 = true := by decide +kernel
theorem famM2_row18 : rowOk famM2 28 (38221 / 10000) (38222 / 10000) 18 = true := by decide +kernel
theorem famM2_row19 : rowOk famM2 28 (38221 / 10000) (38222 / 10000) 19 = true := by decide +kernel
theorem famM2_row20 : rowOk famM2 28 (38221 / 10000) (38222 / 10000) 20 = true := by decide +kernel
theorem famM2_row21 : rowOk famM2 28 (38221 / 10000) (38222 / 10000) 21 = true := by decide +kernel
theorem famM2_row22 : rowOk famM2 28 (38221 / 10000) (38222 / 10000) 22 = true := by decide +kernel
theorem famM2_row23 : rowOk famM2 28 (38221 / 10000) (38222 / 10000) 23 = true := by decide +kernel
theorem famM2_row24 : rowOk famM2 28 (38221 / 10000) (38222 / 10000) 24 = true := by decide +kernel
theorem famM2_row25 : rowOk famM2 28 (38221 / 10000) (38222 / 10000) 25 = true := by decide +kernel
theorem famM2_row26 : rowOk famM2 28 (38221 / 10000) (38222 / 10000) 26 = true := by decide +kernel
theorem famM2_row27 : rowOk famM2 28 (38221 / 10000) (38222 / 10000) 27 = true := by decide +kernel
theorem famM2_row28 : rowOk famM2 28 (38221 / 10000) (38222 / 10000) 28 = true := by decide +kernel

/-- The 29 × 29 boxes pass, row by row in the kernel. -/
theorem famM2_cover : famM2.cover 28 (38221 / 10000) (38222 / 10000) = true :=
  cover_of_rows famM2 fun a ha => by
    interval_cases a
    exacts [famM2_row0, famM2_row1, famM2_row2, famM2_row3, famM2_row4, famM2_row5, famM2_row6, famM2_row7, famM2_row8,
      famM2_row9, famM2_row10, famM2_row11, famM2_row12, famM2_row13, famM2_row14, famM2_row15, famM2_row16,
      famM2_row17, famM2_row18, famM2_row19, famM2_row20, famM2_row21, famM2_row22, famM2_row23, famM2_row24,
      famM2_row25, famM2_row26, famM2_row27, famM2_row28]

noncomputable section

theorem F2_m2 (nu : ℝ) (p : ℂ) : (M3 (nu - 2) p).F2 nu 2 = -1 / 4 := by
  simp only [Inputs.F2, M3, Fin.sum_univ_three, lab, amp, deg]
  simp
  norm_num

/-- The terms of the family m2, by triple (p, q, r):
near(0, 0, 2), far(0, 2, 0), far(2, 0, 0), and the single term. -/
theorem Cg_m2 (w nu : ℝ) (p J : ℂ) :
    Cg (M3 (nu - 2) p) w nu id 2 J = near w nu 1 1 (nu - 2) (-I) (-I) p J + far w nu (-I) p (-I) J
      + far w nu p (-I) (-I) J + single w nu (nu - 2) 1 1 (-1 / 4) p J := by
  have hF := F2_m2 nu p
  simp only [Cg, Fin.sum_univ_three, adm_M3, trip_minus, hF]
  simp [M3, lab, amp]

/-- P_R, the real part of 128·C·Pr/p for the family m2. -/
def PRm2 {R : Type*} [CommRing R] (j nu w : R) : R :=
    -8 * j ^ 3 * w ^ 2 + 56 * j ^ 3 + 24 * j ^ 2 * nu ^ 2 * w ^ 2 - 100 * j ^ 2 * nu * w ^ 2 + 92 * j ^ 2 * w ^ 2
      - 60 * j ^ 2 - 46 * j * nu ^ 2 * w ^ 2 + 172 * j * nu * w ^ 2 - 140 * j * w ^ 2 + 4 * j - 2 * nu ^ 4 * w ^ 4
      + 14 * nu ^ 3 * w ^ 4 - 36 * nu ^ 2 * w ^ 4 + 13 * nu ^ 2 * w ^ 2 + 40 * nu * w ^ 4 - 48 * nu * w ^ 2
      - 16 * w ^ 4 + 44 * w ^ 2

/-- P_I, the imaginary part of 128·C·Pr/p for the family m2. -/
def PIm2 {R : Type*} [CommRing R] (j nu w : R) : R :=
    -16 * j ^ 3 * nu * w + 56 * j ^ 3 * w - 4 * j ^ 2 * nu * w ^ 3 + 84 * j ^ 2 * nu * w + 4 * j ^ 2 * w ^ 3
      - 160 * j ^ 2 * w + 12 * j * nu ^ 3 * w ^ 3 - 64 * j * nu ^ 2 * w ^ 3 + 112 * j * nu * w ^ 3 - 56 * j * nu * w
      - 60 * j * w ^ 3 + 80 * j * w - 9 * nu ^ 3 * w ^ 3 + 48 * nu ^ 2 * w ^ 3 - 84 * nu * w ^ 3 + 6 * nu * w
      + 48 * w ^ 3 - 12 * w

/-- **128·C·Pr = p(P_R + iP_I)** for the family m2, for real j > 2 and ω ≠ 0. -/
theorem Cg_mul_m2 (w nu : ℝ) (p : ℂ) {j : ℝ} (hj : 2 < j) (hw : w ≠ 0) :
    ((128 : ℝ) : ℂ) * (Cg (M3 (nu - 2) p) w nu id 2 (j : ℂ) * Pr w nu (nu - 2) j)
      = p * (PRm2 (j : ℂ) nu w + I * PIm2 (j : ℂ) nu w) := by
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

theorem PRm2_cast (j nu w : ℝ) : PRm2 (j : ℂ) (nu : ℂ) (w : ℂ) = ((PRm2 j nu w : ℝ) : ℂ) := by
  simp only [PRm2]
  push_cast
  ring

theorem PIm2_cast (j nu w : ℝ) : PIm2 (j : ℂ) (nu : ℂ) (w : ℂ) = ((PIm2 j nu w : ℝ) : ℂ) := by
  simp only [PIm2]
  push_cast
  ring

theorem PRm2_scale (nu j w : ℝ) (hnu : nu ≠ 0) (hj : j ≠ 0) :
    PRm2 j nu w = j ^ 3 * nu ^ 1 * ev (1 / nu) (nu / j) w famM2.nR := by
  simp only [famM2, ev, PRm2]
  push_cast
  field_simp
  ring

theorem PIm2_scale (nu j w : ℝ) (hnu : nu ≠ 0) (hj : j ≠ 0) :
    PIm2 j nu w = j ^ 3 * nu ^ 1 * ev (1 / nu) (nu / j) w famM2.nI := by
  simp only [famM2, ev, PIm2]
  push_cast
  field_simp
  ring

theorem prod_scale_m2 (w nu j : ℝ) (hnu : nu ≠ 0) (hj : j ≠ 0) :
    PF w nu (nu - 2) j = j ^ 10 * evP (1 / nu) (nu / j) w famM2.Fs := by
  simp only [famM2, evP, ev, PF]
  push_cast
  field_simp
  ring

theorem evP_pos_m2 (nu j w : ℝ) (hnu : 0 < nu) (hj : 2 < j) : 0 < evP (1 / nu) (nu / j) w famM2.Fs := by
  have hp := PF_pos w nu (nu - 2) hj
  rw [prod_scale_m2 w nu j hnu.ne' (by linarith)] at hp
  exact pos_of_mul_pos_right hp (by positivity)

/-- ‖C‖²·16j⁴∏F = p²ν^2(n_R² + n_I²) at s = 1/ν, u = ν/j for the family m2. -/
theorem norm_C_sq_m2 (nu j w p : ℝ) (hnu : 2 < nu) (hj : 2 < j) (hw : w ≠ 0) :
    ‖Cg (M3 (nu - 2) p) w nu id 2 (j : ℂ)‖ ^ 2 * (16 * j ^ 4 * evP (1 / nu) (nu / j) w famM2.Fs)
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

/-- **§10.2's sup for the family m2 of μ = ν − 2:** j²‖C‖ ≤ 56383/100000·|p|ν^1 for every natural ν ≥ 3 and j ≥ 2ν. -/
theorem C_m2_le (nu j : ℕ) (p : ℝ) (hnu : 3 ≤ nu) (hjn : 2 * nu ≤ j) :
    ‖Cg (M3 ((nu : ℝ) - 2) p) ω nu id 2 j‖ ≤ 56383 / 100000 * |p| * (nu : ℝ) / (j : ℝ) ^ 2 := by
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

end

/-! ## The family m0: λ = 1, d = 2, S = 0.92291 -/

/-- n_R, n_I and the factors F_c of the family m0, with K = 4·S². -/
def famM0 : Fam where
  nR := [(-1, 5, 3, 4), (11, 5, 3, 2), (-1, 4, 3, 4), (2, 4, 3, 2), (-17, 4, 2, 2), (4, 4, 2, 0), (-28, 3, 2, 2),
    (23, 3, 1, 2), (-60, 3, 1, 0), (7, 2, 2, 2), (4, 2, 1, 2), (-20, 2, 0, 2), (56, 2, 0, 0), (-3, 1, 1, 2),
    (16, 1, 0, 2), (-4, 0, 0, 2)]
  nI := [(-6, 5, 3, 3), (6, 5, 3, 1), (-3, 4, 3, 3), (3, 4, 2, 3), (-40, 4, 2, 1), (13, 3, 2, 3), (-16, 3, 2, 1),
    (-5, 3, 1, 3), (80, 3, 1, 1), (-5, 2, 2, 3), (-1, 2, 1, 3), (4, 2, 1, 1), (-28, 2, 0, 1), (1, 1, 2, 3),
    (3, 1, 1, 3), (12, 1, 0, 1), (-1, 0, 1, 3)]
  Fs := [[(1, 2, 2, 0), (4, 1, 1, 0), (1, 0, 2, 2), (4, 0, 0, 0)], [(4, 2, 2, 0), (8, 1, 1, 0), (1, 0, 2, 2),
    (4, 0, 0, 0)], [(1, 2, 2, 2), (1, 2, 2, 0), (-4, 1, 1, 0), (4, 0, 0, 0)], [(1, 2, 2, 2),
    (4, 0, 0, 0)], [(1, 2, 2, 2), (4, 2, 2, 0), (-8, 1, 1, 0), (4, 0, 0, 0)]]
  K := 4 * (92291 / 100000) ^ 2

theorem famM0_row0 : rowOk famM0 12 (38221 / 10000) (38222 / 10000) 0 = true := by decide +kernel
theorem famM0_row1 : rowOk famM0 12 (38221 / 10000) (38222 / 10000) 1 = true := by decide +kernel
theorem famM0_row2 : rowOk famM0 12 (38221 / 10000) (38222 / 10000) 2 = true := by decide +kernel
theorem famM0_row3 : rowOk famM0 12 (38221 / 10000) (38222 / 10000) 3 = true := by decide +kernel
theorem famM0_row4 : rowOk famM0 12 (38221 / 10000) (38222 / 10000) 4 = true := by decide +kernel
theorem famM0_row5 : rowOk famM0 12 (38221 / 10000) (38222 / 10000) 5 = true := by decide +kernel
theorem famM0_row6 : rowOk famM0 12 (38221 / 10000) (38222 / 10000) 6 = true := by decide +kernel
theorem famM0_row7 : rowOk famM0 12 (38221 / 10000) (38222 / 10000) 7 = true := by decide +kernel
theorem famM0_row8 : rowOk famM0 12 (38221 / 10000) (38222 / 10000) 8 = true := by decide +kernel
theorem famM0_row9 : rowOk famM0 12 (38221 / 10000) (38222 / 10000) 9 = true := by decide +kernel
theorem famM0_row10 : rowOk famM0 12 (38221 / 10000) (38222 / 10000) 10 = true := by decide +kernel
theorem famM0_row11 : rowOk famM0 12 (38221 / 10000) (38222 / 10000) 11 = true := by decide +kernel
theorem famM0_row12 : rowOk famM0 12 (38221 / 10000) (38222 / 10000) 12 = true := by decide +kernel

/-- The 13 × 13 boxes pass, row by row in the kernel. -/
theorem famM0_cover : famM0.cover 12 (38221 / 10000) (38222 / 10000) = true :=
  cover_of_rows famM0 fun a ha => by
    interval_cases a
    exacts [famM0_row0, famM0_row1, famM0_row2, famM0_row3, famM0_row4, famM0_row5, famM0_row6, famM0_row7, famM0_row8,
      famM0_row9, famM0_row10, famM0_row11, famM0_row12]

noncomputable section

theorem F2_m0 (nu : ℝ) (p : ℂ) : (M3 (nu - 2) p).F2 nu 0 = -(I * p) / 2 := by
  simp only [Inputs.F2, M3, Fin.sum_univ_three, lab, amp, deg]
  simp
  ring_nf
  simp
  ring

/-- The terms of the family m0, by triple (p, q, r):
far(0, 0, 2), far(0, 0, 2), near(0, 2, 0), far(0, 2, 0), near(2, 0, 0), far(2, 0, 0), and the single term. -/
theorem Cg_m0 (w nu : ℝ) (p J : ℂ) :
    Cg (M3 (nu - 2) p) w nu id 0 J = far w nu (-I) (-I) p J + far w nu (-I) (-I) p J
      + near w nu 1 (nu - 2) 1 (-I) p (-I) J + far w nu (-I) p (-I) J + near w nu (nu - 2) 1 1 p (-I) (-I) J
      + far w nu p (-I) (-I) J + single w nu 1 1 1 (-(I * p) / 2) (-I) J := by
  have hF := F2_m0 nu p
  simp only [Cg, Fin.sum_univ_three, adm_M3, trip_minus, hF]
  simp [M3, lab, amp]
  ring

/-- P_R, the real part of 64·C·Pr/p for the family m0. -/
def PRm0 {R : Type*} [CommRing R] (j nu w : R) : R :=
    -4 * j ^ 3 * nu ^ 2 * w ^ 2 + 16 * j ^ 3 * nu * w ^ 2 - 20 * j ^ 3 * w ^ 2 + 56 * j ^ 3
      - 3 * j ^ 2 * nu ^ 2 * w ^ 2 + 4 * j ^ 2 * nu * w ^ 2 + 23 * j ^ 2 * w ^ 2 - 60 * j ^ 2 + 7 * j * nu ^ 2 * w ^ 2
      - 28 * j * nu * w ^ 2 - 17 * j * w ^ 2 + 4 * j - nu * w ^ 4 + 2 * nu * w ^ 2 - w ^ 4 + 11 * w ^ 2

/-- P_I, the imaginary part of 64·C·Pr/p for the family m0. -/
def PIm0 {R : Type*} [CommRing R] (j nu w : R) : R :=
    12 * j ^ 3 * nu * w - 28 * j ^ 3 * w - j ^ 2 * nu ^ 3 * w ^ 3 + 3 * j ^ 2 * nu ^ 2 * w ^ 3 - j ^ 2 * nu * w ^ 3
      + 4 * j ^ 2 * nu * w - 5 * j ^ 2 * w ^ 3 + 80 * j ^ 2 * w + j * nu ^ 3 * w ^ 3 - 5 * j * nu ^ 2 * w ^ 3
      + 13 * j * nu * w ^ 3 - 16 * j * nu * w + 3 * j * w ^ 3 - 40 * j * w - 3 * nu * w ^ 3 - 6 * w ^ 3 + 6 * w

/-- **64·C·Pr = p(P_R + iP_I)** for the family m0, for real j > 2, ν > 2 and ω ≠ 0. -/
theorem Cg_mul_m0 (w nu : ℝ) (p : ℂ) {j : ℝ} (hj : 2 < j) (hnu : 2 < nu) (hw : w ≠ 0) :
    ((64 : ℝ) : ℂ) * (Cg (M3 (nu - 2) p) w nu id 0 (j : ℂ) * Pr w nu 1 j)
      = p * (PRm0 (j : ℂ) nu w + I * PIm0 (j : ℂ) nu w) := by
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

theorem PRm0_cast (j nu w : ℝ) : PRm0 (j : ℂ) (nu : ℂ) (w : ℂ) = ((PRm0 j nu w : ℝ) : ℂ) := by
  simp only [PRm0]
  push_cast
  ring

theorem PIm0_cast (j nu w : ℝ) : PIm0 (j : ℂ) (nu : ℂ) (w : ℂ) = ((PIm0 j nu w : ℝ) : ℂ) := by
  simp only [PIm0]
  push_cast
  ring

theorem PRm0_scale (nu j w : ℝ) (hnu : nu ≠ 0) (hj : j ≠ 0) :
    PRm0 j nu w = j ^ 3 * nu ^ 2 * ev (1 / nu) (nu / j) w famM0.nR := by
  simp only [famM0, ev, PRm0]
  push_cast
  field_simp
  ring

theorem PIm0_scale (nu j w : ℝ) (hnu : nu ≠ 0) (hj : j ≠ 0) :
    PIm0 j nu w = j ^ 3 * nu ^ 2 * ev (1 / nu) (nu / j) w famM0.nI := by
  simp only [famM0, ev, PIm0]
  push_cast
  field_simp
  ring

theorem prod_scale_m0 (w nu j : ℝ) (hnu : nu ≠ 0) (hj : j ≠ 0) :
    PF w nu 1 j = j ^ 10 * evP (1 / nu) (nu / j) w famM0.Fs := by
  simp only [famM0, evP, ev, PF]
  push_cast
  field_simp
  ring

theorem evP_pos_m0 (nu j w : ℝ) (hnu : 0 < nu) (hj : 2 < j) : 0 < evP (1 / nu) (nu / j) w famM0.Fs := by
  have hp := PF_pos w nu 1 hj
  rw [prod_scale_m0 w nu j hnu.ne' (by linarith)] at hp
  exact pos_of_mul_pos_right hp (by positivity)

/-- ‖C‖²·4j⁴∏F = p²ν^4(n_R² + n_I²) at s = 1/ν, u = ν/j for the family m0. -/
theorem norm_C_sq_m0 (nu j w p : ℝ) (hnu : 2 < nu) (hj : 2 < j) (hw : w ≠ 0) :
    ‖Cg (M3 (nu - 2) p) w nu id 0 (j : ℂ)‖ ^ 2 * (4 * j ^ 4 * evP (1 / nu) (nu / j) w famM0.Fs)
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

/-- **§10.2's sup for the family m0 of μ = ν − 2:** j²‖C‖ ≤ 92291/100000·|p|ν^2 for every natural ν ≥ 3 and j ≥ 2ν. -/
theorem C_m0_le (nu j : ℕ) (p : ℝ) (hnu : 3 ≤ nu) (hjn : 2 * nu ≤ j) :
    ‖Cg (M3 ((nu : ℝ) - 2) p) ω nu id 0 j‖ ≤ 92291 / 100000 * |p| * (nu : ℝ) ^ 2 / (j : ℝ) ^ 2 := by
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

end

noncomputable section

/-! ## §10's tail bound for μ = ν − 2 with `hW` and `hC` proved -/

/-- `hC` of `tail_split_minus_W`: the sups of its families. -/
theorem hC_minus_all (nu j : ℕ) (p : ℝ) (hnu : 3 ≤ nu) (hjn : 2 * nu ≤ j) :
    ∀ i, ‖![Cg (M3 ((nu : ℝ) - 2) p) ω nu id 2 j, Cg (M3 ((nu : ℝ) - 2) p) ω nu id 0 j] i‖
      ≤ ![56383 / 100000, 92291 / 100000] i * |p| * (nu : ℝ) ^ ![1, 2] i / (j : ℝ) ^ 2 := by
  intro i
  fin_cases i
  · simpa using C_m2_le nu j p hnu hjn
  · simpa using C_m0_le nu j p hnu hjn

/-- **§10's tail bound for μ = ν − 2:** |ΔR_j/K_ν| ≤ 28.4492|p|ν/j² for every natural ν ≥ 3 and j ≥ max(2ν, 10). -/
theorem tail_split_minus_WC (nu j : ℕ) (p : ℝ) (hnu : 3 ≤ nu) (hj : 10 ≤ j) (hjn : 2 * nu ≤ j) :
    ‖dR (M3 ((nu : ℝ) - 2) p) ω nu j‖ ≤ 284492 / 10000 * |p| * nu / (j : ℝ) ^ 2 :=
  Route3W.tail_split_minus_W nu j p hnu hj hjn (hC_minus_all nu j p hnu hjn)

end

end DSS.Route3SupMinus
