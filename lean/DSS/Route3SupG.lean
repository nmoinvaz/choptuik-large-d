import DSS.Route3Sup

/-!
# P6 route 3: what §10.2's six remaining sups share (notes/P6_route3.md §10.2; #1135)

`Route3Sup.lean` proves the sup of the family ν of μ = ν. The six other families of `hC` (index k of the inputs
`M3 μ p` for μ = ν − 2, ν, ν + 2) are proved in `Route3SupMinus.lean`, `Route3SupZero.lean` and `Route3SupPlus.lean`
from the lemmas here, which hold for any label λ of the family (λ = 1, −1 or μ):

1. `near_mul`, `far_mul`, `single_mul`: each term of `Cg` times
   Pr = (J + α_ν)(J + β_ν)(J + α_λ − 1)(J + β_λ − 1)(J + β_λ − 2) is a polynomial in J, α_ν, β_ν, α_λ, β_λ
   (the de-mixing term for λ ≠ ν and ω ≠ 0).
2. `sq_norm_Pr`, `PF_pos`: ‖Pr‖² = PF/1024 with PF = ∏_c ((2j + k_c)² + (X_c ω)²) > 0 for j > 2.
3. `norm_id`: K₀C·Q = p(P_R + iP_I) with real P_R, P_I gives K₀²‖C‖²‖Q‖² = p²(P_R² + P_I²).
4. `bound_of`: ‖C‖ ≤ S|p|ν^d/j² from the norm identity in s = 1/ν, u = ν/j and the cover's n_R² + n_I² ≤ c₀S²∏F.
5. `rowOk`, `cover_of_rows`: a cover is the conjunction of its rows, so that each row is a theorem of its own.
-/

namespace DSS.Route3SupG

open Complex Finset DSS.Route3 DSS.Route3Split DSS.Route3Interior DSS.Route3Sup
open DSS.Route3Cancel (near far single r0 r1 r2 T1 Inputs A al be facts A_sub1 A_sub2)

/-- `Fam.ok` on the boxes (a, c), c ≤ n, of the row a of the n-grid. -/
def rowOk (f : Fam) (n : ℕ) (w0 w1 : ℚ) (a : ℕ) : Bool :=
  (List.range (n + 1)).all fun c => f.ok (grid n w0 w1 a c)

/-- The cover is the conjunction of its rows. -/
theorem cover_of_rows (f : Fam) {n : ℕ} {w0 w1 : ℚ} (h : ∀ a < n + 1, rowOk f n w0 w1 a = true) :
    f.cover n w0 w1 = true := by
  simp only [Fam.cover, List.all_eq_true, List.mem_range]
  intro a ha
  have := h a ha
  simpa only [rowOk, List.all_eq_true, List.mem_range] using this

noncomputable section

/-- (J + α_ν)(J + β_ν)(J + α_λ − 1)(J + β_λ − 1)(J + β_λ − 2). -/
def Pr (w nu lr : ℝ) (J : ℂ) : ℂ :=
  (J + al w nu) * (J + be w nu) * (J + (al w lr - 1)) * (J + (be w lr - 1)) * (J + (be w lr - 2))

/-- A triple's near-end terms times `Pr`, with e = d_p d_q d_r and t = T₁^{λ_q} + T₁^{λ_p}. -/
def NP (J b c d e t : ℂ) : ℂ :=
  -(e / 8) * (J * (J + b) * (J + (c - 1)) * (J + (d - 2)) + (J + 1) * (J + (c - 1)) * (J + (d - 1)) * (J + (d - 2)))
    - e * t / 16 * (J * (J - 1) * (J + b) + J * (J + 1) * (J + (d - 2)))

theorem near_mul (w nu lp lq lr : ℝ) (dp dq dr : ℂ) {j : ℝ} (hj : 2 < j) :
    near w nu lp lq lr dp dq dr j * Pr w nu lr j
      = NP j (be w nu) (al w lr) (be w lr) (dp * dq * dr) (T1 w lq + T1 w lp) := by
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

theorem far_mul (w nu lr : ℝ) (dp dq dr : ℂ) {j : ℝ} (hj : 2 < j) :
    far w nu dp dq dr j * Pr w nu lr j
      = -(dp * dq * dr) / 8 * (((j : ℂ) + (al w lr - 1)) * ((j : ℂ) + (be w lr - 1)) * ((j : ℂ) + (be w lr - 2))) := by
  obtain ⟨e0, e1, e2, e3, e4, -⟩ := facts w nu lr hj
  simp only [far, r0, A, Pr]
  generalize al w nu = a at e3 ⊢
  generalize be w nu = b at e4 ⊢
  field_simp

/-- The de-mixing term times `Pr`: with c − a = d − b = iω(λ − ν)/2 the ratio A^λ/A^ν − 1 has the numerator
(c − a)(2J + a + d), and the factor iω(ν − λ) cancels. -/
theorem single_mul (w nu lr : ℝ) (F2 dr : ℂ) {j : ℝ} (hj : 2 < j) (hl : nu - lr ≠ 0) (hw : w ≠ 0) :
    single w nu lr 1 1 F2 dr j * Pr w nu lr j
      = F2 * dr / 2 * ((2 * (j : ℂ) + al w nu + be w lr)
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

/-- ∏_c ((2j + k_c)² + (X_c w)²) with (k, X) = (1, ν), (2, ν), (−1, λ), (0, λ), (−2, λ). -/
def PF (w nu lr j : ℝ) : ℝ :=
  ((2 * j + 1) ^ 2 + (nu * w) ^ 2) * ((2 * j + 2) ^ 2 + (nu * w) ^ 2) * ((2 * j - 1) ^ 2 + (lr * w) ^ 2)
    * ((2 * j) ^ 2 + (lr * w) ^ 2) * ((2 * j - 2) ^ 2 + (lr * w) ^ 2)

/-- ‖Pr‖² = PF/1024. -/
theorem sq_norm_Pr (w nu lr j : ℝ) : ‖Pr w nu lr (j : ℂ)‖ ^ 2 = PF w nu lr j / 1024 := by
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

theorem PF_pos (w nu lr : ℝ) {j : ℝ} (hj : 2 < j) : 0 < PF w nu lr j := by
  have h1 : (0 : ℝ) < 2 * j - 2 := by linarith
  have h2 : (0 : ℝ) < 2 * j - 1 := by linarith
  have h3 : (0 : ℝ) < 2 * j := by linarith
  have h4 : (0 : ℝ) < 2 * j + 1 := by linarith
  have h5 : (0 : ℝ) < 2 * j + 2 := by linarith
  simp only [PF]
  positivity

/-- From K₀C·Q = p(P_R + iP_I) with P_R, P_I real: K₀²‖C‖²‖Q‖² = p²(P_R² + P_I²). -/
theorem norm_id {C Q : ℂ} {K0 p PR PI : ℝ} (h : (K0 : ℂ) * (C * Q) = p * (PR + I * PI)) :
    K0 ^ 2 * (‖C‖ ^ 2 * ‖Q‖ ^ 2) = p ^ 2 * (PR ^ 2 + PI ^ 2) := by
  have e : ‖(PR : ℂ) + PI * I‖ ^ 2 = PR ^ 2 + PI ^ 2 := by rw [Complex.sq_norm, normSq_add_mul_I]
  rw [mul_comm I] at h
  have h2 := congrArg (fun z => ‖z‖ ^ 2) h
  simp only [norm_mul, mul_pow, Complex.norm_real, Real.norm_eq_abs, sq_abs] at h2
  rw [e] at h2
  exact h2

/-- ‖C‖ ≤ S|p|ν^d/j² from the norm identity ‖C‖²·c₀j⁴E = p²ν^{2d}N and the cover's N ≤ c₀S²E. -/
theorem bound_of {C : ℂ} {p nu j c0 S E N : ℝ} (d : ℕ) (hj : 0 < j) (hE : 0 < E) (hc0 : 0 < c0) (hS : 0 ≤ S)
    (hnu : 0 ≤ nu) (hid : ‖C‖ ^ 2 * (c0 * j ^ 4 * E) = p ^ 2 * nu ^ (2 * d) * N) (hN : N ≤ c0 * S ^ 2 * E) :
    ‖C‖ ≤ S * |p| * nu ^ d / j ^ 2 := by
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
