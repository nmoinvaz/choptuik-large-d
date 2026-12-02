import DSS.DarbouxSigma
import DSS.DigammaSeries

/-!
# σ₁'s F sum in closed form (proof/D_entire.md §6.4; FORMAL.md row 16, part B; #1135)

F(j) = N(j)/D(j) (`symF_ND`), with D(j) = 2∏_c(−2ij + ω + ci) over c = −2, …, 2. Its five poles
q_c = c/2 − iω/2 (`qc`) are simple, so F(j) = Σ_c r_c/(j − q_c) with r_c = iN(q_c)/(4P_c),
P_c = ∏_{c′≠c}(c − c′) = 24, −6, 4, −6, 24 (`symF_pf`), and Σ_c r_c = 0 (`rc_sum`): the cancellation of §6.2.
With the digamma series (`DSS.DigammaSeries.hasSum_digamma_sub`), for J ≥ 2,
Σ_{j≥J} F(j) = −Σ_c r_c (ψ(J − q_c) − ψ(J)) (`hasSum_F`), `exact_sigma.sum_F`'s closed form. The poles are simple,
so the Hurwitz ζ(k, J − p) terms (k ≥ 2) of §6.4 do not occur for F.
-/

namespace DSS.DarbouxSigmaF

open Complex Finset DSS.Route3Cancel DSS.DarbouxSigma

noncomputable section

/-- N(j) = j³ NFx(1/j), F's numerator. -/
def Nj (w : ℝ) (j : ℂ) : ℂ :=
  -8 * (w ^ 2 + 2 * I * w - 7) * j ^ 3 - 4 * I * (w ^ 3 + 6 * I * w ^ 2 - 21 * w - 15 * I) * j ^ 2
    + 2 * I * (6 * w ^ 3 + 19 * I * w ^ 2 - 28 * w - 2 * I) * j - w * (w + I) * (w + 2 * I) * (2 * w + 3 * I)

/-- D(j) = j⁵ DFx(1/j), F's denominator. -/
def Dj (w : ℝ) (j : ℂ) : ℂ :=
  2 * (-2 * I * j + w) * (-2 * I * j + w - 2 * I) * (-2 * I * j + w - I) * (-2 * I * j + w + I)
    * (-2 * I * j + w + 2 * I)

/-- The pole q_c = c/2 − iω/2. -/
def qc (w : ℝ) (c : ℂ) : ℂ := c / 2 - I * w / 2

/-- The residue r_c = iN(q_c)/(4P_c). -/
def rc (w : ℝ) (c P : ℂ) : ℂ := I * Nj w (qc w c) / (4 * P)

/-- F's partial fractions Σ_c r_c/(j − q_c). -/
def PF (w : ℝ) (j : ℂ) : ℂ :=
  rc w (-2) 24 / (j - qc w (-2)) + rc w (-1) (-6) / (j - qc w (-1)) + rc w 0 4 / (j - qc w 0)
    + rc w 1 (-6) / (j - qc w 1) + rc w 2 24 / (j - qc w 2)

theorem Nj_eq (w : ℝ) (n : ℕ) : ((n + 2 : ℕ) : ℂ) ^ 3 * NFx w (1 / (n + 2 : ℕ)) = Nj w (n + 2 : ℕ) := by
  have h : (n : ℂ) + 2 ≠ 0 := by exact_mod_cast (by omega : n + 2 ≠ 0)
  simp only [NFx, Nj]
  push_cast
  field_simp

theorem Dj_eq (w : ℝ) (n : ℕ) : ((n + 2 : ℕ) : ℂ) ^ 5 * DFx w (1 / (n + 2 : ℕ)) = Dj w (n + 2 : ℕ) := by
  have h : (n : ℂ) + 2 ≠ 0 := by exact_mod_cast (by omega : n + 2 ≠ 0)
  simp only [DFx, Dj]
  push_cast
  field_simp
  ring

/-- **F = N/D** for j ≥ 2. -/
theorem symF_ND (w : ℝ) (n : ℕ) : symF w (n + 2 : ℕ) * Dj w (n + 2 : ℕ) = Nj w (n + 2 : ℕ) := by
  rw [← Nj_eq, ← Dj_eq, ← symF_x w n]
  ring

/-- Each factor of D has imaginary part c − 2j ≠ 0 for j ≥ 2. -/
theorem sub_qc_ne (w : ℝ) (n : ℕ) {c : ℂ} (hc : c.re ≤ 2) : ((n + 2 : ℕ) : ℂ) - qc w c ≠ 0 := by
  intro e
  have := congrArg re e
  simp [qc] at this
  linarith [(Nat.cast_nonneg n : (0 : ℝ) ≤ n)]

/-- D = −64i ∏_c (j − q_c). -/
theorem Dj_prod (w : ℝ) (j : ℂ) :
    Dj w j = -64 * I * ((j - qc w (-2)) * (j - qc w (-1)) * (j - qc w 0) * (j - qc w 1) * (j - qc w 2)) := by
  simp only [Dj, qc]
  ring_nf
  obtain ⟨i2, i3, i4, i5, i6, -⟩ := I_pows
  simp only [i2, i3, i4, i5, i6]
  ring_nf

/-- The five-term cancellation: (Σ r_c/a_c) · K∏a = K Σ r_c ∏_{c′≠c} a_{c′}. -/
theorem pf_clear {a0 a1 a2 a3 a4 : ℂ} (r0 r1 r2 r3 r4 K : ℂ) (h0 : a0 ≠ 0) (h1 : a1 ≠ 0) (h2 : a2 ≠ 0)
    (h3 : a3 ≠ 0) (h4 : a4 ≠ 0) :
    (r0 / a0 + r1 / a1 + r2 / a2 + r3 / a3 + r4 / a4) * (K * (a0 * a1 * a2 * a3 * a4)) =
      K * (r0 * (a1 * a2 * a3 * a4) + r1 * (a0 * a2 * a3 * a4) + r2 * (a0 * a1 * a3 * a4)
        + r3 * (a0 * a1 * a2 * a4) + r4 * (a0 * a1 * a2 * a3)) := by
  field_simp

set_option maxHeartbeats 1600000 in
/-- N = −64i Σ_c r_c ∏_{c′≠c}(j − q_{c′}), identically in j and ω. -/
theorem Nj_pf (w : ℝ) (j : ℂ) :
    Nj w j = -64 * I * (rc w (-2) 24 * ((j - qc w (-1)) * (j - qc w 0) * (j - qc w 1) * (j - qc w 2))
      + rc w (-1) (-6) * ((j - qc w (-2)) * (j - qc w 0) * (j - qc w 1) * (j - qc w 2))
      + rc w 0 4 * ((j - qc w (-2)) * (j - qc w (-1)) * (j - qc w 1) * (j - qc w 2))
      + rc w 1 (-6) * ((j - qc w (-2)) * (j - qc w (-1)) * (j - qc w 0) * (j - qc w 2))
      + rc w 2 24 * ((j - qc w (-2)) * (j - qc w (-1)) * (j - qc w 0) * (j - qc w 1))) := by
  simp only [rc, Nj, qc]
  ring_nf
  obtain ⟨i2, i3, i4, i5, -⟩ := I_pows
  simp only [i2, i3, i4, i5]
  ring_nf

/-- **F's partial fractions**: F(j) = Σ_c r_c/(j − q_c) for j ≥ 2. -/
theorem symF_pf (w : ℝ) (n : ℕ) : symF w (n + 2 : ℕ) = PF w (n + 2 : ℕ) := by
  have s0 : ((n + 2 : ℕ) : ℂ) - qc w (-2) ≠ 0 := sub_qc_ne w n (by norm_num)
  have s1 : ((n + 2 : ℕ) : ℂ) - qc w (-1) ≠ 0 := sub_qc_ne w n (by norm_num)
  have s2 : ((n + 2 : ℕ) : ℂ) - qc w 0 ≠ 0 := sub_qc_ne w n (by norm_num)
  have s3 : ((n + 2 : ℕ) : ℂ) - qc w 1 ≠ 0 := sub_qc_ne w n (by norm_num)
  have s4 : ((n + 2 : ℕ) : ℂ) - qc w 2 ≠ 0 := sub_qc_ne w n (by norm_num)
  have hD : Dj w (n + 2 : ℕ) ≠ 0 := by
    rw [Dj_prod]
    exact mul_ne_zero (mul_ne_zero (by norm_num) I_ne_zero)
      (mul_ne_zero (mul_ne_zero (mul_ne_zero (mul_ne_zero s0 s1) s2) s3) s4)
  rw [← mul_left_inj' hD, symF_ND, PF, Dj_prod, pf_clear _ _ _ _ _ _ s0 s1 s2 s3 s4, Nj_pf]

/-- **The residues sum to zero** (F = O(j⁻²)). -/
theorem rc_sum (w : ℝ) : rc w (-2) 24 + rc w (-1) (-6) + rc w 0 4 + rc w 1 (-6) + rc w 2 24 = 0 := by
  simp only [rc, Nj, qc]
  ring

/-- One pole's tail: Σ_{n≥0} r(1/(J + n − q) − 1/(J + n)) = r(ψ(J) − ψ(J − q)) when Re(J − q) > 0. -/
theorem hasSum_pole (r q : ℂ) (J : ℕ) (hJ : 0 < J) (hq : 0 < ((J : ℂ) - q).re) :
    HasSum (fun n : ℕ => r * (1 / ((n : ℂ) + (J - q)) - 1 / ((n : ℂ) + J)))
      (r * (Complex.digamma J - Complex.digamma (J - q))) :=
  (DSS.DigammaSeries.hasSum_digamma_sub (z := (J : ℂ)) (by simpa using hJ) hq).mul_left r

theorem re_J_sub (w : ℝ) {J : ℕ} (hJ : 2 ≤ J) {c : ℂ} (hc : c.re ≤ 2) : 0 < ((J : ℂ) - qc w c).re := by
  have : (2 : ℝ) ≤ J := by exact_mod_cast hJ
  simp [qc]
  linarith

/-- **The F sum in closed form**: for J ≥ 2, Σ_{j≥J} F(j) = −Σ_c r_c (ψ(J − q_c) − ψ(J)). -/
theorem hasSum_F (w : ℝ) {J : ℕ} (hJ : 2 ≤ J) :
    HasSum (fun n : ℕ => symF w (J + n : ℕ))
      (-(rc w (-2) 24 * (Complex.digamma (J - qc w (-2)) - Complex.digamma J)
        + rc w (-1) (-6) * (Complex.digamma (J - qc w (-1)) - Complex.digamma J)
        + rc w 0 4 * (Complex.digamma (J - qc w 0) - Complex.digamma J)
        + rc w 1 (-6) * (Complex.digamma (J - qc w 1) - Complex.digamma J)
        + rc w 2 24 * (Complex.digamma (J - qc w 2) - Complex.digamma J))) := by
  have hJ0 : 0 < J := by omega
  have h := ((((hasSum_pole (rc w (-2) 24) (qc w (-2)) J hJ0 (re_J_sub w hJ (c := -2) (by norm_num))).add
    (hasSum_pole (rc w (-1) (-6)) (qc w (-1)) J hJ0 (re_J_sub w hJ (c := -1) (by norm_num)))).add
    (hasSum_pole (rc w 0 4) (qc w 0) J hJ0 (re_J_sub w hJ (c := 0) (by norm_num)))).add
    (hasSum_pole (rc w 1 (-6)) (qc w 1) J hJ0 (re_J_sub w hJ (c := 1) (by norm_num)))).add
    (hasSum_pole (rc w 2 24) (qc w 2) J hJ0 (re_J_sub w hJ (c := 2) (by norm_num)))
  convert h using 1
  · funext n
    obtain ⟨m, hm⟩ : ∃ m, J + n = m + 2 := ⟨J + n - 2, by omega⟩
    rw [hm, symF_pf, PF]
    have hx : ((m + 2 : ℕ) : ℂ) = (n : ℂ) + J := by
      have : ((J + n : ℕ) : ℂ) = ((m + 2 : ℕ) : ℂ) := by rw [hm]
      push_cast at this ⊢
      rw [← this]
      ring
    rw [hx]
    have hn : (n : ℂ) + J ≠ 0 := by
      have : (0 : ℝ) < (n : ℝ) + J := by positivity
      exact_mod_cast this.ne'
    have e : ∀ q : ℂ, (n : ℂ) + J - q = (n : ℂ) + (J - q) := fun q => by ring
    simp only [e]
    linear_combination (1 / ((n : ℂ) + J)) * rc_sum w
  · ring

/-! ## Controls (false statements, proved false) -/

/-- The residues do not vanish one by one: r_0 = ω(ω² − 1)/4 is 3/2 at ω = 2, so `rc_sum` is a cancellation. -/
theorem control_rc0 : ¬ ∀ w : ℝ, rc w 0 4 = 0 := by
  intro h
  have := h 2
  simp only [rc, Nj, qc] at this
  ring_nf at this
  obtain ⟨i2, i3, i4, i5, -⟩ := I_pows
  simp only [i2, i3, i4, i5] at this
  norm_num [Complex.ext_iff] at this

/-- The poles are at c/2 − iω/2, not c/2 + iω/2: D(iω/2) = 160 at ω = 1. -/
theorem control_pole_sign : ¬ ∀ w : ℝ, Dj w (I * w / 2) = 0 := by
  intro h
  have := h 1
  simp only [Dj] at this
  ring_nf at this
  obtain ⟨i2, -, i4, -, i6, -, i8, -, i10, -⟩ := I_pows
  simp only [i2, i4, i6, i8, i10] at this
  norm_num [Complex.ext_iff] at this

/-- J ≥ 2 is needed: Re(1 − q_2) = 0 for every ω, so the series from J = 1 meets the pole q_2 = 1 at ω = 0. -/
theorem control_J_one : ¬ ∀ w : ℝ, 0 < ((1 : ℂ) - qc w 2).re := by
  intro h
  have := h 0
  simp [qc] at this

end

end DSS.DarbouxSigmaF
