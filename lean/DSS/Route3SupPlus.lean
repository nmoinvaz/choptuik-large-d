import DSS.Route3SupG

/-!
# P6 route 3: §10.2's sups for μ = ν + 2 (notes/P6_route3.md §10.2; #1135)

The families of `hC` in `Route3W.tail_split_plus_W` for the inputs `M3 μ p`, by the method of `Route3Sup.lean` with
the lemmas of `Route3SupG.lean`: p2 (k = 2, λ = ν + 2, d = 1, S = 1.1776) and p1 (k = 1, λ = −1, d = 2, S = 2.6324).
For each family X:
1. `Cg_X` expands the coefficient into its triples' near-end and far-end terms and the single term, and `Cg_mul_X`
   gives K₀·C·Pr = p(P_R + iP_I) with real polynomials P_R, P_I (i² = −1).
2. `norm_C_sq_X`: ‖C‖²·c₀j⁴∏F = p²ν^{2d}(n_R² + n_I²) in s = 1/ν and u = ν/j.
3. `famX_cover`: n_R² + n_I² ≤ c₀S²∏F on (n + 1)² boxes with ω ∈ [3.8221, 3.8222], one theorem per row of boxes
   (`famX_rowA`, by `decide +kernel`) joined by `cover_of_rows`.
4. `C_X_le`: ‖C‖ ≤ S|p|ν^d/j² for every natural ν ≥ 3 and j ≥ 2ν.

`hC_plus_all` assembles `hC`, and `tail_split_plus_WC` is §10's tail bound for μ = ν + 2 with `hW` and `hC` proved.
-/

namespace DSS.Route3SupPlus

open Complex Finset DSS.Route3 DSS.Route3Split DSS.Route3Interior DSS.Route3Sup DSS.Route3SupG
open DSS.Route3Cancel (near far single r0 r1 r2 T1 Inputs A al be facts A_sub1 A_sub2)

/-! ## The family p2: λ = ν + 2, d = 1, S = 1.1776 -/

/-- n_R, n_I and the factors F_c of the family p2, with K = 16·S². -/
def famP2 : Fam where
  nR := [(-16, 4, 3, 4), (44, 4, 3, 2), (-40, 3, 3, 4), (48, 3, 3, 2), (-140, 3, 2, 2), (4, 3, 2, 0), (-36, 2, 3, 4),
    (13, 2, 3, 2), (-172, 2, 2, 2), (92, 2, 1, 2), (-60, 2, 1, 0), (-14, 1, 3, 4), (-46, 1, 2, 2), (100, 1, 1, 2),
    (-8, 1, 0, 2), (56, 1, 0, 0), (-2, 0, 3, 4), (24, 0, 1, 2)]
  nI := [(-48, 4, 3, 3), (12, 4, 3, 1), (-84, 3, 3, 3), (6, 3, 3, 1), (60, 3, 2, 3), (-80, 3, 2, 1), (-48, 2, 3, 3),
    (112, 2, 2, 3), (-56, 2, 2, 1), (-4, 2, 1, 3), (160, 2, 1, 1), (-9, 1, 3, 3), (64, 1, 2, 3), (-4, 1, 1, 3),
    (84, 1, 1, 1), (-56, 1, 0, 1), (12, 0, 2, 3), (-16, 0, 0, 1)]
  Fs := [[(1, 2, 2, 0), (4, 1, 1, 0), (1, 0, 2, 2), (4, 0, 0, 0)], [(4, 2, 2, 0), (8, 1, 1, 0), (1, 0, 2, 2),
    (4, 0, 0, 0)], [(4, 2, 2, 2), (1, 2, 2, 0), (4, 1, 2, 2), (-4, 1, 1, 0), (1, 0, 2, 2),
    (4, 0, 0, 0)], [(4, 2, 2, 2), (4, 1, 2, 2), (1, 0, 2, 2), (4, 0, 0, 0)], [(4, 2, 2, 2), (4, 2, 2, 0),
    (4, 1, 2, 2), (-8, 1, 1, 0), (1, 0, 2, 2), (4, 0, 0, 0)]]
  K := 16 * (11776 / 10000) ^ 2

theorem famP2_row0 : rowOk famP2 16 (38221 / 10000) (38222 / 10000) 0 = true := by decide +kernel
theorem famP2_row1 : rowOk famP2 16 (38221 / 10000) (38222 / 10000) 1 = true := by decide +kernel
theorem famP2_row2 : rowOk famP2 16 (38221 / 10000) (38222 / 10000) 2 = true := by decide +kernel
theorem famP2_row3 : rowOk famP2 16 (38221 / 10000) (38222 / 10000) 3 = true := by decide +kernel
theorem famP2_row4 : rowOk famP2 16 (38221 / 10000) (38222 / 10000) 4 = true := by decide +kernel
theorem famP2_row5 : rowOk famP2 16 (38221 / 10000) (38222 / 10000) 5 = true := by decide +kernel
theorem famP2_row6 : rowOk famP2 16 (38221 / 10000) (38222 / 10000) 6 = true := by decide +kernel
theorem famP2_row7 : rowOk famP2 16 (38221 / 10000) (38222 / 10000) 7 = true := by decide +kernel
theorem famP2_row8 : rowOk famP2 16 (38221 / 10000) (38222 / 10000) 8 = true := by decide +kernel
theorem famP2_row9 : rowOk famP2 16 (38221 / 10000) (38222 / 10000) 9 = true := by decide +kernel
theorem famP2_row10 : rowOk famP2 16 (38221 / 10000) (38222 / 10000) 10 = true := by decide +kernel
theorem famP2_row11 : rowOk famP2 16 (38221 / 10000) (38222 / 10000) 11 = true := by decide +kernel
theorem famP2_row12 : rowOk famP2 16 (38221 / 10000) (38222 / 10000) 12 = true := by decide +kernel
theorem famP2_row13 : rowOk famP2 16 (38221 / 10000) (38222 / 10000) 13 = true := by decide +kernel
theorem famP2_row14 : rowOk famP2 16 (38221 / 10000) (38222 / 10000) 14 = true := by decide +kernel
theorem famP2_row15 : rowOk famP2 16 (38221 / 10000) (38222 / 10000) 15 = true := by decide +kernel
theorem famP2_row16 : rowOk famP2 16 (38221 / 10000) (38222 / 10000) 16 = true := by decide +kernel

/-- The 17 × 17 boxes pass, row by row in the kernel. -/
theorem famP2_cover : famP2.cover 16 (38221 / 10000) (38222 / 10000) = true :=
  cover_of_rows famP2 fun a ha => by
    interval_cases a
    exacts [famP2_row0, famP2_row1, famP2_row2, famP2_row3, famP2_row4, famP2_row5, famP2_row6, famP2_row7, famP2_row8,
      famP2_row9, famP2_row10, famP2_row11, famP2_row12, famP2_row13, famP2_row14, famP2_row15, famP2_row16]

noncomputable section

theorem F2_p2 (nu : ℝ) (p : ℂ) : (M3 (nu + 2) p).F2 nu 2 = -1 / 4 := by
  simp only [Inputs.F2, M3, Fin.sum_univ_three, lab, amp, deg]
  simp
  norm_num

/-- The terms of the family p2, by triple (p, q, r):
near(1, 1, 2), far(1, 2, 1), far(2, 1, 1), and the single term. -/
theorem Cg_p2 (w nu : ℝ) (p J : ℂ) :
    Cg (M3 (nu + 2) p) w nu id 2 J = near w nu (-1) (-1) (nu + 2) I I p J + far w nu I p I J + far w nu p I I J
      + single w nu (nu + 2) 1 1 (-1 / 4) p J := by
  have hF := F2_p2 nu p
  simp only [Cg, Fin.sum_univ_three, adm_M3, trip_plus, hF]
  simp [M3, lab, amp]

/-- P_R, the real part of 128·C·Pr/p for the family p2. -/
def PRp2 {R : Type*} [CommRing R] (j nu w : R) : R :=
    -8 * j ^ 3 * w ^ 2 + 56 * j ^ 3 + 24 * j ^ 2 * nu ^ 2 * w ^ 2 + 100 * j ^ 2 * nu * w ^ 2 + 92 * j ^ 2 * w ^ 2
      - 60 * j ^ 2 - 46 * j * nu ^ 2 * w ^ 2 - 172 * j * nu * w ^ 2 - 140 * j * w ^ 2 + 4 * j - 2 * nu ^ 4 * w ^ 4
      - 14 * nu ^ 3 * w ^ 4 - 36 * nu ^ 2 * w ^ 4 + 13 * nu ^ 2 * w ^ 2 - 40 * nu * w ^ 4 + 48 * nu * w ^ 2
      - 16 * w ^ 4 + 44 * w ^ 2

/-- P_I, the imaginary part of 128·C·Pr/p for the family p2. -/
def PIp2 {R : Type*} [CommRing R] (j nu w : R) : R :=
    -16 * j ^ 3 * nu * w - 56 * j ^ 3 * w - 4 * j ^ 2 * nu * w ^ 3 + 84 * j ^ 2 * nu * w - 4 * j ^ 2 * w ^ 3
      + 160 * j ^ 2 * w + 12 * j * nu ^ 3 * w ^ 3 + 64 * j * nu ^ 2 * w ^ 3 + 112 * j * nu * w ^ 3 - 56 * j * nu * w
      + 60 * j * w ^ 3 - 80 * j * w - 9 * nu ^ 3 * w ^ 3 - 48 * nu ^ 2 * w ^ 3 - 84 * nu * w ^ 3 + 6 * nu * w
      - 48 * w ^ 3 + 12 * w

/-- **128·C·Pr = p(P_R + iP_I)** for the family p2, for real j > 2 and ω ≠ 0. -/
theorem Cg_mul_p2 (w nu : ℝ) (p : ℂ) {j : ℝ} (hj : 2 < j) (hw : w ≠ 0) :
    ((128 : ℝ) : ℂ) * (Cg (M3 (nu + 2) p) w nu id 2 (j : ℂ) * Pr w nu (nu + 2) j)
      = p * (PRp2 (j : ℂ) nu w + I * PIp2 (j : ℂ) nu w) := by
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

theorem PRp2_cast (j nu w : ℝ) : PRp2 (j : ℂ) (nu : ℂ) (w : ℂ) = ((PRp2 j nu w : ℝ) : ℂ) := by
  simp only [PRp2]
  push_cast
  ring

theorem PIp2_cast (j nu w : ℝ) : PIp2 (j : ℂ) (nu : ℂ) (w : ℂ) = ((PIp2 j nu w : ℝ) : ℂ) := by
  simp only [PIp2]
  push_cast
  ring

theorem PRp2_scale (nu j w : ℝ) (hnu : nu ≠ 0) (hj : j ≠ 0) :
    PRp2 j nu w = j ^ 3 * nu ^ 1 * ev (1 / nu) (nu / j) w famP2.nR := by
  simp only [famP2, ev, PRp2]
  push_cast
  field_simp
  ring

theorem PIp2_scale (nu j w : ℝ) (hnu : nu ≠ 0) (hj : j ≠ 0) :
    PIp2 j nu w = j ^ 3 * nu ^ 1 * ev (1 / nu) (nu / j) w famP2.nI := by
  simp only [famP2, ev, PIp2]
  push_cast
  field_simp
  ring

theorem prod_scale_p2 (w nu j : ℝ) (hnu : nu ≠ 0) (hj : j ≠ 0) :
    PF w nu (nu + 2) j = j ^ 10 * evP (1 / nu) (nu / j) w famP2.Fs := by
  simp only [famP2, evP, ev, PF]
  push_cast
  field_simp
  ring

theorem evP_pos_p2 (nu j w : ℝ) (hnu : 0 < nu) (hj : 2 < j) : 0 < evP (1 / nu) (nu / j) w famP2.Fs := by
  have hp := PF_pos w nu (nu + 2) hj
  rw [prod_scale_p2 w nu j hnu.ne' (by linarith)] at hp
  exact pos_of_mul_pos_right hp (by positivity)

/-- ‖C‖²·16j⁴∏F = p²ν^2(n_R² + n_I²) at s = 1/ν, u = ν/j for the family p2. -/
theorem norm_C_sq_p2 (nu j w p : ℝ) (hnu : 2 < nu) (hj : 2 < j) (hw : w ≠ 0) :
    ‖Cg (M3 (nu + 2) p) w nu id 2 (j : ℂ)‖ ^ 2 * (16 * j ^ 4 * evP (1 / nu) (nu / j) w famP2.Fs)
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

/-- **§10.2's sup for the family p2 of μ = ν + 2:** j²‖C‖ ≤ 11776/10000·|p|ν^1 for every natural ν ≥ 3 and j ≥ 2ν. -/
theorem C_p2_le (nu j : ℕ) (p : ℝ) (hnu : 3 ≤ nu) (hjn : 2 * nu ≤ j) :
    ‖Cg (M3 ((nu : ℝ) + 2) p) ω nu id 2 j‖ ≤ 11776 / 10000 * |p| * (nu : ℝ) / (j : ℝ) ^ 2 := by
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

end

/-! ## The family p1: λ = −1, d = 2, S = 2.6324 -/

/-- n_R, n_I and the factors F_c of the family p1, with K = 4·S². -/
def famP1 : Fam where
  nR := [(-1, 5, 3, 4), (11, 5, 3, 2), (1, 4, 3, 4), (-2, 4, 3, 2), (-17, 4, 2, 2), (4, 4, 2, 0), (28, 3, 2, 2),
    (23, 3, 1, 2), (-60, 3, 1, 0), (7, 2, 2, 2), (-4, 2, 1, 2), (-20, 2, 0, 2), (56, 2, 0, 0), (-3, 1, 1, 2),
    (-16, 1, 0, 2), (-4, 0, 0, 2)]
  nI := [(6, 5, 3, 3), (-6, 5, 3, 1), (-3, 4, 3, 3), (-3, 4, 2, 3), (40, 4, 2, 1), (13, 3, 2, 3), (-16, 3, 2, 1),
    (5, 3, 1, 3), (-80, 3, 1, 1), (5, 2, 2, 3), (-1, 2, 1, 3), (4, 2, 1, 1), (28, 2, 0, 1), (1, 1, 2, 3),
    (-3, 1, 1, 3), (12, 1, 0, 1), (-1, 0, 1, 3)]
  Fs := [[(1, 2, 2, 0), (4, 1, 1, 0), (1, 0, 2, 2), (4, 0, 0, 0)], [(4, 2, 2, 0), (8, 1, 1, 0), (1, 0, 2, 2),
    (4, 0, 0, 0)], [(1, 2, 2, 2), (1, 2, 2, 0), (-4, 1, 1, 0), (4, 0, 0, 0)], [(1, 2, 2, 2),
    (4, 0, 0, 0)], [(1, 2, 2, 2), (4, 2, 2, 0), (-8, 1, 1, 0), (4, 0, 0, 0)]]
  K := 4 * (26324 / 10000) ^ 2

theorem famP1_row0 : rowOk famP1 60 (38221 / 10000) (38222 / 10000) 0 = true := by decide +kernel
theorem famP1_row1 : rowOk famP1 60 (38221 / 10000) (38222 / 10000) 1 = true := by decide +kernel
theorem famP1_row2 : rowOk famP1 60 (38221 / 10000) (38222 / 10000) 2 = true := by decide +kernel
theorem famP1_row3 : rowOk famP1 60 (38221 / 10000) (38222 / 10000) 3 = true := by decide +kernel
theorem famP1_row4 : rowOk famP1 60 (38221 / 10000) (38222 / 10000) 4 = true := by decide +kernel
theorem famP1_row5 : rowOk famP1 60 (38221 / 10000) (38222 / 10000) 5 = true := by decide +kernel
theorem famP1_row6 : rowOk famP1 60 (38221 / 10000) (38222 / 10000) 6 = true := by decide +kernel
theorem famP1_row7 : rowOk famP1 60 (38221 / 10000) (38222 / 10000) 7 = true := by decide +kernel
theorem famP1_row8 : rowOk famP1 60 (38221 / 10000) (38222 / 10000) 8 = true := by decide +kernel
theorem famP1_row9 : rowOk famP1 60 (38221 / 10000) (38222 / 10000) 9 = true := by decide +kernel
theorem famP1_row10 : rowOk famP1 60 (38221 / 10000) (38222 / 10000) 10 = true := by decide +kernel
theorem famP1_row11 : rowOk famP1 60 (38221 / 10000) (38222 / 10000) 11 = true := by decide +kernel
theorem famP1_row12 : rowOk famP1 60 (38221 / 10000) (38222 / 10000) 12 = true := by decide +kernel
theorem famP1_row13 : rowOk famP1 60 (38221 / 10000) (38222 / 10000) 13 = true := by decide +kernel
theorem famP1_row14 : rowOk famP1 60 (38221 / 10000) (38222 / 10000) 14 = true := by decide +kernel
theorem famP1_row15 : rowOk famP1 60 (38221 / 10000) (38222 / 10000) 15 = true := by decide +kernel
theorem famP1_row16 : rowOk famP1 60 (38221 / 10000) (38222 / 10000) 16 = true := by decide +kernel
theorem famP1_row17 : rowOk famP1 60 (38221 / 10000) (38222 / 10000) 17 = true := by decide +kernel
theorem famP1_row18 : rowOk famP1 60 (38221 / 10000) (38222 / 10000) 18 = true := by decide +kernel
theorem famP1_row19 : rowOk famP1 60 (38221 / 10000) (38222 / 10000) 19 = true := by decide +kernel
theorem famP1_row20 : rowOk famP1 60 (38221 / 10000) (38222 / 10000) 20 = true := by decide +kernel
theorem famP1_row21 : rowOk famP1 60 (38221 / 10000) (38222 / 10000) 21 = true := by decide +kernel
theorem famP1_row22 : rowOk famP1 60 (38221 / 10000) (38222 / 10000) 22 = true := by decide +kernel
theorem famP1_row23 : rowOk famP1 60 (38221 / 10000) (38222 / 10000) 23 = true := by decide +kernel
theorem famP1_row24 : rowOk famP1 60 (38221 / 10000) (38222 / 10000) 24 = true := by decide +kernel
theorem famP1_row25 : rowOk famP1 60 (38221 / 10000) (38222 / 10000) 25 = true := by decide +kernel
theorem famP1_row26 : rowOk famP1 60 (38221 / 10000) (38222 / 10000) 26 = true := by decide +kernel
theorem famP1_row27 : rowOk famP1 60 (38221 / 10000) (38222 / 10000) 27 = true := by decide +kernel
theorem famP1_row28 : rowOk famP1 60 (38221 / 10000) (38222 / 10000) 28 = true := by decide +kernel
theorem famP1_row29 : rowOk famP1 60 (38221 / 10000) (38222 / 10000) 29 = true := by decide +kernel
theorem famP1_row30 : rowOk famP1 60 (38221 / 10000) (38222 / 10000) 30 = true := by decide +kernel
theorem famP1_row31 : rowOk famP1 60 (38221 / 10000) (38222 / 10000) 31 = true := by decide +kernel
theorem famP1_row32 : rowOk famP1 60 (38221 / 10000) (38222 / 10000) 32 = true := by decide +kernel
theorem famP1_row33 : rowOk famP1 60 (38221 / 10000) (38222 / 10000) 33 = true := by decide +kernel
theorem famP1_row34 : rowOk famP1 60 (38221 / 10000) (38222 / 10000) 34 = true := by decide +kernel
theorem famP1_row35 : rowOk famP1 60 (38221 / 10000) (38222 / 10000) 35 = true := by decide +kernel
theorem famP1_row36 : rowOk famP1 60 (38221 / 10000) (38222 / 10000) 36 = true := by decide +kernel
theorem famP1_row37 : rowOk famP1 60 (38221 / 10000) (38222 / 10000) 37 = true := by decide +kernel
theorem famP1_row38 : rowOk famP1 60 (38221 / 10000) (38222 / 10000) 38 = true := by decide +kernel
theorem famP1_row39 : rowOk famP1 60 (38221 / 10000) (38222 / 10000) 39 = true := by decide +kernel
theorem famP1_row40 : rowOk famP1 60 (38221 / 10000) (38222 / 10000) 40 = true := by decide +kernel
theorem famP1_row41 : rowOk famP1 60 (38221 / 10000) (38222 / 10000) 41 = true := by decide +kernel
theorem famP1_row42 : rowOk famP1 60 (38221 / 10000) (38222 / 10000) 42 = true := by decide +kernel
theorem famP1_row43 : rowOk famP1 60 (38221 / 10000) (38222 / 10000) 43 = true := by decide +kernel
theorem famP1_row44 : rowOk famP1 60 (38221 / 10000) (38222 / 10000) 44 = true := by decide +kernel
theorem famP1_row45 : rowOk famP1 60 (38221 / 10000) (38222 / 10000) 45 = true := by decide +kernel
theorem famP1_row46 : rowOk famP1 60 (38221 / 10000) (38222 / 10000) 46 = true := by decide +kernel
theorem famP1_row47 : rowOk famP1 60 (38221 / 10000) (38222 / 10000) 47 = true := by decide +kernel
theorem famP1_row48 : rowOk famP1 60 (38221 / 10000) (38222 / 10000) 48 = true := by decide +kernel
theorem famP1_row49 : rowOk famP1 60 (38221 / 10000) (38222 / 10000) 49 = true := by decide +kernel
theorem famP1_row50 : rowOk famP1 60 (38221 / 10000) (38222 / 10000) 50 = true := by decide +kernel
theorem famP1_row51 : rowOk famP1 60 (38221 / 10000) (38222 / 10000) 51 = true := by decide +kernel
theorem famP1_row52 : rowOk famP1 60 (38221 / 10000) (38222 / 10000) 52 = true := by decide +kernel
theorem famP1_row53 : rowOk famP1 60 (38221 / 10000) (38222 / 10000) 53 = true := by decide +kernel
theorem famP1_row54 : rowOk famP1 60 (38221 / 10000) (38222 / 10000) 54 = true := by decide +kernel
theorem famP1_row55 : rowOk famP1 60 (38221 / 10000) (38222 / 10000) 55 = true := by decide +kernel
theorem famP1_row56 : rowOk famP1 60 (38221 / 10000) (38222 / 10000) 56 = true := by decide +kernel
theorem famP1_row57 : rowOk famP1 60 (38221 / 10000) (38222 / 10000) 57 = true := by decide +kernel
theorem famP1_row58 : rowOk famP1 60 (38221 / 10000) (38222 / 10000) 58 = true := by decide +kernel
theorem famP1_row59 : rowOk famP1 60 (38221 / 10000) (38222 / 10000) 59 = true := by decide +kernel
theorem famP1_row60 : rowOk famP1 60 (38221 / 10000) (38222 / 10000) 60 = true := by decide +kernel

/-- The 61 × 61 boxes pass, row by row in the kernel. -/
theorem famP1_cover : famP1.cover 60 (38221 / 10000) (38222 / 10000) = true :=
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

noncomputable section

theorem F2_p1 (nu : ℝ) (p : ℂ) : (M3 (nu + 2) p).F2 nu 1 = I * p / 2 := by
  simp only [Inputs.F2, M3, Fin.sum_univ_three, lab, amp, deg]
  simp
  ring_nf
  simp
  ring

/-- The terms of the family p1, by triple (p, q, r):
far(1, 1, 2), far(1, 1, 2), near(1, 2, 1), far(1, 2, 1), near(2, 1, 1), far(2, 1, 1), and the single term. -/
theorem Cg_p1 (w nu : ℝ) (p J : ℂ) :
    Cg (M3 (nu + 2) p) w nu id 1 J = far w nu I I p J + far w nu I I p J + near w nu (-1) (nu + 2) (-1) I p I J
      + far w nu I p I J + near w nu (nu + 2) (-1) (-1) p I I J + far w nu p I I J
      + single w nu (-1) 1 1 (I * p / 2) I J := by
  have hF := F2_p1 nu p
  simp only [Cg, Fin.sum_univ_three, adm_M3, trip_plus, hF]
  simp [M3, lab, amp]
  ring

/-- P_R, the real part of 64·C·Pr/p for the family p1. -/
def PRp1 {R : Type*} [CommRing R] (j nu w : R) : R :=
    -4 * j ^ 3 * nu ^ 2 * w ^ 2 - 16 * j ^ 3 * nu * w ^ 2 - 20 * j ^ 3 * w ^ 2 + 56 * j ^ 3
      - 3 * j ^ 2 * nu ^ 2 * w ^ 2 - 4 * j ^ 2 * nu * w ^ 2 + 23 * j ^ 2 * w ^ 2 - 60 * j ^ 2 + 7 * j * nu ^ 2 * w ^ 2
      + 28 * j * nu * w ^ 2 - 17 * j * w ^ 2 + 4 * j + nu * w ^ 4 - 2 * nu * w ^ 2 - w ^ 4 + 11 * w ^ 2

/-- P_I, the imaginary part of 64·C·Pr/p for the family p1. -/
def PIp1 {R : Type*} [CommRing R] (j nu w : R) : R :=
    12 * j ^ 3 * nu * w + 28 * j ^ 3 * w - j ^ 2 * nu ^ 3 * w ^ 3 - 3 * j ^ 2 * nu ^ 2 * w ^ 3 - j ^ 2 * nu * w ^ 3
      + 4 * j ^ 2 * nu * w + 5 * j ^ 2 * w ^ 3 - 80 * j ^ 2 * w + j * nu ^ 3 * w ^ 3 + 5 * j * nu ^ 2 * w ^ 3
      + 13 * j * nu * w ^ 3 - 16 * j * nu * w - 3 * j * w ^ 3 + 40 * j * w - 3 * nu * w ^ 3 + 6 * w ^ 3 - 6 * w

/-- **64·C·Pr = p(P_R + iP_I)** for the family p1, for real j > 2, ν > 2 and ω ≠ 0. -/
theorem Cg_mul_p1 (w nu : ℝ) (p : ℂ) {j : ℝ} (hj : 2 < j) (hnu : 2 < nu) (hw : w ≠ 0) :
    ((64 : ℝ) : ℂ) * (Cg (M3 (nu + 2) p) w nu id 1 (j : ℂ) * Pr w nu (-1) j)
      = p * (PRp1 (j : ℂ) nu w + I * PIp1 (j : ℂ) nu w) := by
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

theorem PRp1_cast (j nu w : ℝ) : PRp1 (j : ℂ) (nu : ℂ) (w : ℂ) = ((PRp1 j nu w : ℝ) : ℂ) := by
  simp only [PRp1]
  push_cast
  ring

theorem PIp1_cast (j nu w : ℝ) : PIp1 (j : ℂ) (nu : ℂ) (w : ℂ) = ((PIp1 j nu w : ℝ) : ℂ) := by
  simp only [PIp1]
  push_cast
  ring

theorem PRp1_scale (nu j w : ℝ) (hnu : nu ≠ 0) (hj : j ≠ 0) :
    PRp1 j nu w = j ^ 3 * nu ^ 2 * ev (1 / nu) (nu / j) w famP1.nR := by
  simp only [famP1, ev, PRp1]
  push_cast
  field_simp
  ring

theorem PIp1_scale (nu j w : ℝ) (hnu : nu ≠ 0) (hj : j ≠ 0) :
    PIp1 j nu w = j ^ 3 * nu ^ 2 * ev (1 / nu) (nu / j) w famP1.nI := by
  simp only [famP1, ev, PIp1]
  push_cast
  field_simp
  ring

theorem prod_scale_p1 (w nu j : ℝ) (hnu : nu ≠ 0) (hj : j ≠ 0) :
    PF w nu (-1) j = j ^ 10 * evP (1 / nu) (nu / j) w famP1.Fs := by
  simp only [famP1, evP, ev, PF]
  push_cast
  field_simp
  ring

theorem evP_pos_p1 (nu j w : ℝ) (hnu : 0 < nu) (hj : 2 < j) : 0 < evP (1 / nu) (nu / j) w famP1.Fs := by
  have hp := PF_pos w nu (-1) hj
  rw [prod_scale_p1 w nu j hnu.ne' (by linarith)] at hp
  exact pos_of_mul_pos_right hp (by positivity)

/-- ‖C‖²·4j⁴∏F = p²ν^4(n_R² + n_I²) at s = 1/ν, u = ν/j for the family p1. -/
theorem norm_C_sq_p1 (nu j w p : ℝ) (hnu : 2 < nu) (hj : 2 < j) (hw : w ≠ 0) :
    ‖Cg (M3 (nu + 2) p) w nu id 1 (j : ℂ)‖ ^ 2 * (4 * j ^ 4 * evP (1 / nu) (nu / j) w famP1.Fs)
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

/-- **§10.2's sup for the family p1 of μ = ν + 2:** j²‖C‖ ≤ 26324/10000·|p|ν^2 for every natural ν ≥ 3 and j ≥ 2ν. -/
theorem C_p1_le (nu j : ℕ) (p : ℝ) (hnu : 3 ≤ nu) (hjn : 2 * nu ≤ j) :
    ‖Cg (M3 ((nu : ℝ) + 2) p) ω nu id 1 j‖ ≤ 26324 / 10000 * |p| * (nu : ℝ) ^ 2 / (j : ℝ) ^ 2 := by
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

end

noncomputable section

/-! ## §10's tail bound for μ = ν + 2 with `hW` and `hC` proved -/

/-- `hC` of `tail_split_plus_W`: the sups of its families. -/
theorem hC_plus_all (nu j : ℕ) (p : ℝ) (hnu : 3 ≤ nu) (hjn : 2 * nu ≤ j) :
    ∀ i, ‖![Cg (M3 ((nu : ℝ) + 2) p) ω nu id 2 j, Cg (M3 ((nu : ℝ) + 2) p) ω nu id 1 j] i‖
      ≤ ![11776 / 10000, 26324 / 10000] i * |p| * (nu : ℝ) ^ ![1, 2] i / (j : ℝ) ^ 2 := by
  intro i
  fin_cases i
  · simpa using C_p2_le nu j p hnu hjn
  · simpa using C_p1_le nu j p hnu hjn

/-- **§10's tail bound for μ = ν + 2:** |ΔR_j/K_ν| ≤ 4766110|p|ν/j² for every natural ν ≥ 3 and j ≥ max(2ν, 10). -/
theorem tail_split_plus_WC (nu j : ℕ) (p : ℝ) (hnu : 3 ≤ nu) (hj : 10 ≤ j) (hjn : 2 * nu ≤ j) :
    ‖dR (M3 ((nu : ℝ) + 2) p) ω nu j‖ ≤ 4766110 * |p| * nu / (j : ℝ) ^ 2 :=
  Route3W.tail_split_plus_W nu j p hnu hj hjn (hC_plus_all nu j p hnu hjn)

end

end DSS.Route3SupPlus
