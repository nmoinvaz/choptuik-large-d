import Mathlib
import DSS.Proposition2

/-!
# Two free-field facts (notes/LOW_D.md §6; notes/LARGE_D_FACTORED.md §3; proof/FORMAL.md row 51; #1313)

1. **The free wave at n = 1** (notes/LOW_D.md §6). The coefficient of the non-analytic light-cone branch
   (1 − x²)^(−1/2 − s) of the regular solution is C(1, s) = Γ(s + ½)/(Γ((1 + s)/2) Γ(1 + s/2)) (`C1`). For
   s = iμω, ω ≠ 0 real and μ odd, no Γ argument is a pole, each Γ is differentiable (so the three values are finite) and
   non-zero, and C(1, s) ≠ 0 (`C1_ne_zero`). This is the case n = 1 of `DSS.Proposition2.Cns_ne_zero`, which holds for
   every n: `C1_eq_Cns` says C(1, s) is `Cns 1 s`. The row's remark "row 2 starts at n ≥ 2" is not what the Lean
   statement of row 2 has (it takes every n : ℕ); the paper's Proposition 2 may.
   The note's numerical check (the solution, both first-order equations and Gauss's formula at 40 digits for μ = 1, 3, 5)
   is not in Lean; `Proposition2*.lean` proves the connection formula.
2. **The binomial series of the Choptuik form** (notes/LARGE_D_FACTORED.md §3). Σ_{k ≥ N} C(k, N) λ^(k−N) = (1 −
   λ)^(−N−1) for |λ| < 1, in a complete normed field (`binom_series` with k = N + j, `binom_series_ge` over k ≥ N,
   `binom_series_zpow` with the power (1 − λ)^(−N−1) written as a `zpow`). At λ = 1/2 the sum is 2^(N+1)
   (`half_series`): the note's "2^(N+1)". The note's statements about the gain's size at n = 98 and about
   `anchor_noise.py` are numerical and are not here.

Each theorem that is not a control has a mutation in `review/MustFail1313d.lean`; the controls are statements proved
false: `C1_control` (C(1, s) = 0 at s = −1/2, a pole of Γ(s + ½): Lean's Γ is 0 there) and `binom_control`
((1 − λ)^(−N) in place of (1 − λ)^(−N−1), at N = 0, λ = 1/2).
-/

namespace DSS.FreeFieldFacts

open Complex Filter Topology Finset

noncomputable section

/-- C(1, s) = Γ(s + ½)/(Γ((1 + s)/2) Γ(1 + s/2)). -/
def C1 (s : ℂ) : ℂ := Gamma (s + 1 / 2) / (Gamma ((1 + s) / 2) * Gamma (1 + s / 2))

/-- C(1, s) is the n = 1 case of the paper's C(n, s) = Γ((n+1)/2) Γ(s+1−n/2)/(Γ((1+s)/2) Γ((2+s)/2)). -/
theorem C1_eq_Cns (s : ℂ) : C1 s = DSS.Proposition2.Cns 1 s := by
  unfold C1 DSS.Proposition2.Cns
  have h1 : ((((1 : ℕ) : ℂ) + 1) / 2) = 1 := by norm_num
  have h2 : s + 1 - (((1 : ℕ) : ℂ)) / 2 = s + 1 / 2 := by push_cast; ring
  have h3 : (2 + s) / 2 = 1 + s / 2 := by ring
  rw [h1, h2, h3, Complex.Gamma_one]
  ring

/-- **C(1, s) is finite and non-zero on the imaginary axis.** For ω ≠ 0 real, μ odd and s = iμω: the three Γ
arguments are not poles, so each Γ is differentiable there and non-zero, and C(1, s) ≠ 0. -/
theorem C1_ne_zero (w : ℝ) (hw : w ≠ 0) (μ : ℤ) (hμ : Odd μ) :
    let s : ℂ := ((μ * w : ℝ) : ℂ) * I
    (∀ k : ℕ, s + 1 / 2 ≠ -k) ∧ (∀ k : ℕ, (1 + s) / 2 ≠ -k) ∧ (∀ k : ℕ, 1 + s / 2 ≠ -k) ∧
      DifferentiableAt ℂ Gamma (s + 1 / 2) ∧ DifferentiableAt ℂ Gamma ((1 + s) / 2) ∧
      DifferentiableAt ℂ Gamma (1 + s / 2) ∧ Gamma (s + 1 / 2) ≠ 0 ∧ Gamma ((1 + s) / 2) ≠ 0 ∧
      Gamma (1 + s / 2) ≠ 0 ∧ C1 s ≠ 0 := by
  intro s
  have hμ0 : (μ : ℝ) ≠ 0 := by
    have : μ ≠ 0 := by rintro rfl; simp at hμ
    exact_mod_cast this
  have him : (μ : ℝ) * w ≠ 0 := mul_ne_zero hμ0 hw
  have h1 : ∀ k : ℕ, s + 1 / 2 ≠ -k := DSS.Proposition2.not_pole_of_im (by simp [s, him])
  have h2 : ∀ k : ℕ, (1 + s) / 2 ≠ -k := DSS.Proposition2.not_pole_of_im (by simp [s, him])
  have h3 : ∀ k : ℕ, 1 + s / 2 ≠ -k := DSS.Proposition2.not_pole_of_im (by simp [s, him])
  refine ⟨h1, h2, h3, Complex.differentiableAt_Gamma _ h1, Complex.differentiableAt_Gamma _ h2,
    Complex.differentiableAt_Gamma _ h3, Gamma_ne_zero h1, Gamma_ne_zero h2, Gamma_ne_zero h3, ?_⟩
  unfold C1
  exact div_ne_zero (Gamma_ne_zero h1) (mul_ne_zero (Gamma_ne_zero h2) (Gamma_ne_zero h3))

section series

variable {𝕜 : Type*} [NormedField 𝕜]

/-- Σ_j C(N + j, N) λ^j = (1 − λ)^(−N−1) for |λ| < 1 (the sum over k = N + j of C(k, N) λ^(k−N)). -/
theorem binom_series (N : ℕ) {l : 𝕜} (hl : ‖l‖ < 1) :
    HasSum (fun j : ℕ => ((N + j).choose N : 𝕜) * l ^ j) (((1 - l)⁻¹) ^ (N + 1)) := by
  have h := hasSum_choose_mul_geometric_of_norm_lt_one' N hl
  rw [Ring.inverse_eq_inv'] at h
  simpa [add_comm] using h

/-- The same with the power written as a `zpow`. -/
theorem binom_series_zpow (N : ℕ) {l : 𝕜} (hl : ‖l‖ < 1) :
    HasSum (fun j : ℕ => ((N + j).choose N : 𝕜) * l ^ j) ((1 - l) ^ (-((N : ℤ) + 1))) := by
  rw [show (-((N : ℤ) + 1)) = -((N + 1 : ℕ) : ℤ) by push_cast; ring, zpow_neg, zpow_natCast, ← inv_pow]
  exact binom_series N hl

/-- **The binomial series of the Choptuik form.** Over k ≥ N: Σ_{k ≥ N} C(k, N) λ^(k−N) = (1 − λ)^(−N−1), as a sum over
all k ∈ ℕ with the terms k < N, which are C(k, N) = 0, left out (set to 0). -/
theorem binom_series_ge (N : ℕ) {l : 𝕜} (hl : ‖l‖ < 1) :
    HasSum (fun k : ℕ => if N ≤ k then (k.choose N : 𝕜) * l ^ (k - N) else 0) (((1 - l)⁻¹) ^ (N + 1)) := by
  set f : ℕ → 𝕜 := fun k => if N ≤ k then (k.choose N : 𝕜) * l ^ (k - N) else 0 with hfdef
  have hf : ∑ i ∈ Finset.range N, f i = 0 :=
    Finset.sum_eq_zero (fun i hi => by simp [hfdef, not_le.2 (Finset.mem_range.1 hi)])
  refine (hasSum_nat_add_iff' N).1 ?_
  rw [hf, sub_zero]
  convert binom_series N hl using 1
  ext j
  simp [hfdef, add_comm]

end series

/-- At λ = 1/2 the sum is 2^(N+1): the gain of the note's Choptuik form. -/
theorem half_series (N : ℕ) :
    HasSum (fun j : ℕ => ((N + j).choose N : ℝ) * (1 / 2) ^ j) (2 ^ (N + 1)) := by
  have := binom_series N (l := (1 / 2 : ℝ)) (by norm_num [abs_of_pos])
  convert this using 2
  norm_num

/-- Control of `C1_ne_zero`: without the hypotheses on s the claim fails, since Γ(s + ½) has a pole at s = −½
(Lean's Γ is 0 there, so C(1, −½) = 0). -/
theorem C1_control : ¬ ∀ s : ℂ, C1 s ≠ 0 := by
  intro h
  apply h (-1 / 2)
  unfold C1
  have : (-1 / 2 : ℂ) + 1 / 2 = 0 := by ring
  rw [this, Complex.Gamma_zero]
  simp

/-- Control of `binom_series`: (1 − λ)^(−N) in place of (1 − λ)^(−N−1) is false, at N = 0, λ = 1/2 (the sum is 2). -/
theorem binom_control : ¬ ∀ (N : ℕ) (l : ℝ), ‖l‖ < 1 →
    HasSum (fun j : ℕ => ((N + j).choose N : ℝ) * l ^ j) ((1 - l)⁻¹ ^ N) := by
  intro h
  have h1 := h 0 (1 / 2) (by norm_num [abs_of_pos])
  have h2 := binom_series 0 (l := (1 / 2 : ℝ)) (by norm_num [abs_of_pos])
  have := h1.unique h2
  norm_num at this

end

end DSS.FreeFieldFacts
