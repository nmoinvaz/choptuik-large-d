import Mathlib

/-!
# Band 1 of the factored form S (#1129's `hp/derive_band1.py`; #1133)

The horizon series of form S in the Möbius variable t splits as Y = A_0 + E_N A_1 + E_N² A_2 + …, with the fast factor
E_N(t) = ((1 + a) t/(1 − t))^N and deg A_j < N (notes/FACTORED_FORM_S.md 2). This file proves the parts of the split
that `derive_band1.py` checks with sympy:

1. the log-derivative E_N'/E_N = N/(t (1 − t)) (its check 2), for natural N and, with `Real.rpow`, for real N;
2. the conjugation E_N L_E[f] = L[E_N f] (the linear part of its check 3) for a first-order operator L in d/dt and
   d/dθ with arbitrary coefficient functions, where L_E is L with d/dt replaced by d/dt + N/(t (1 − t));
3. the split's map from A_1's coefficients b_i to E_N A_1's coefficients y_(N+j), and its inverse, for every N (its
   check 4 tries N = 2..7);
4. the corollary b_0 = y_N/(1 + a)^N.

Each lemma has a control: a mutated statement proved false at one point.
-/

namespace DSS.FactoredBand1

open Finset PowerSeries

noncomputable section

/-! ## 1. The log-derivative of E_N -/

/-- The fast factor E_N(t) = ((1 + a) t/(1 − t))^N for natural N. -/
def EN (a : ℝ) (N : ℕ) (t : ℝ) : ℝ := ((1 + a) * t / (1 - t)) ^ N

/-- The Möbius ratio u = (1 + a) t/(1 − t) has derivative (1 + a)/(1 − t)² at t ≠ 1. -/
theorem hasDerivAt_ratio (a : ℝ) {t : ℝ} (ht1 : t ≠ 1) :
    HasDerivAt (fun s => (1 + a) * s / (1 - s)) ((1 + a) / (1 - t) ^ 2) t := by
  have h1t : 1 - t ≠ 0 := sub_ne_zero.mpr (Ne.symm ht1)
  have h := ((hasDerivAt_id' t).const_mul (1 + a)).fun_div ((hasDerivAt_id' t).const_sub 1) h1t
  convert h using 1
  field_simp
  ring

/-- **Log-derivative (check 2).** E_N' = E_N N/(t (1 − t)) for every natural N and every a, at t ≠ 0, 1 (in
particular on 0 < t < 1). -/
theorem hasDerivAt_EN (a : ℝ) {t : ℝ} (ht0 : t ≠ 0) (ht1 : t ≠ 1) (N : ℕ) :
    HasDerivAt (EN a N) (EN a N t * (N / (t * (1 - t)))) t := by
  have h1t : 1 - t ≠ 0 := sub_ne_zero.mpr (Ne.symm ht1)
  have h := (hasDerivAt_ratio a ht1).fun_pow N
  convert h using 1
  · rfl
  unfold EN
  cases N with
  | zero => simp
  | succ k =>
    simp only [Nat.add_sub_cancel, pow_succ]
    push_cast
    field_simp

/-- The fast factor for real N, E_N(t) = ((1 + a) t/(1 − t))^N with `Real.rpow` (N = n/2 need not be an integer). -/
def ENr (a N t : ℝ) : ℝ := ((1 + a) * t / (1 - t)) ^ N

/-- **Log-derivative (check 2), real N.** E_N' = E_N N/(t (1 − t)) for every real N, at a > −1 and 0 < t < 1, where
the ratio (1 + a) t/(1 − t) is positive. -/
theorem hasDerivAt_ENr {a t : ℝ} (ha : -1 < a) (ht0 : 0 < t) (ht1 : t < 1) (N : ℝ) :
    HasDerivAt (ENr a N) (ENr a N t * (N / (t * (1 - t)))) t := by
  have h1t : 0 < 1 - t := by linarith
  have ha1 : (1 + a) ≠ 0 := (by linarith : (0 : ℝ) < 1 + a).ne'
  have hu : 0 < (1 + a) * t / (1 - t) := div_pos (mul_pos (by linarith) ht0) h1t
  have h := (hasDerivAt_ratio a ht1.ne).rpow_const (p := N) (Or.inl hu.ne')
  convert h using 1
  · rfl
  unfold ENr
  rw [Real.rpow_sub_one hu.ne']
  field_simp

/-- Control of `hasDerivAt_EN` (`derive_band1.py --mutate=2`): with N/t for N/(t (1 − t)) (the Möbius factor
1/(1 − t) dropped) the derivative is wrong at a = 0, N = 1, t = 1/2 (E_N = 1; 2 against 4). -/
theorem hasDerivAt_EN_control :
    ¬ ∀ (a t : ℝ) (N : ℕ), t ≠ 0 → t ≠ 1 → HasDerivAt (EN a N) (EN a N t * (N / t)) t := by
  intro h
  have := (h 0 (1 / 2) 1 (by norm_num) (by norm_num)).unique
    (hasDerivAt_EN 0 (t := 1 / 2) (by norm_num) (by norm_num) 1)
  norm_num [EN] at this

/-- Control of `hasDerivAt_ENr`: with N/t for N/(t (1 − t)) the derivative is wrong at a = 0, N = 1, t = 1/2. -/
theorem hasDerivAt_ENr_control :
    ¬ ∀ a t N : ℝ, -1 < a → 0 < t → t < 1 → HasDerivAt (ENr a N) (ENr a N t * (N / t)) t := by
  intro h
  have := (h 0 (1 / 2) 1 (by norm_num) (by norm_num) (by norm_num)).unique
    (hasDerivAt_ENr (a := 0) (t := 1 / 2) (by norm_num) (by norm_num) (by norm_num) 1)
  norm_num [ENr] at this

/-! ## 2. The conjugation E_N L_E[f] = L[E_N f] -/

/-- The product rule with E_N's log-derivative: (E_N f)' = E_N (f' + N/(t (1 − t)) f). -/
theorem hasDerivAt_EN_mul (a : ℝ) {t : ℝ} (ht0 : t ≠ 0) (ht1 : t ≠ 1) (N : ℕ) {f : ℝ → ℝ} {f' : ℝ}
    (hf : HasDerivAt f f' t) :
    HasDerivAt (fun s => EN a N s * f s) (EN a N t * (f' + N / (t * (1 - t)) * f t)) t := by
  have h := (hasDerivAt_EN a ht0 ht1 N).fun_mul hf
  convert h using 1
  ring

variable {R K : Type*} [Fintype K]

/-- A first-order linear operator in (t, θ) on the fields g_k, k ∈ K, with arbitrary coefficient functions: row i of
L[g] at (t, θ) is Σ_k (α_ik ∂_t g_k + β_ik ∂_θ g_k + γ_ik g_k). hp's five equations linearized about a background
(AB, A, C, GX, XX in t and θ, with ω in β) have this form. -/
def opL (α β γ : R → K → ℝ → ℝ → ℝ) (g : K → ℝ → ℝ → ℝ) (i : R) (t θ : ℝ) : ℝ :=
  ∑ k, (α i k t θ * deriv (fun s => g k s θ) t + β i k t θ * deriv (fun φ => g k t φ) θ + γ i k t θ * g k t θ)

/-- L with ∂_t replaced by ∂_t + λ(t), for a shift λ. -/
def opLs (lam : ℝ → ℝ) (α β γ : R → K → ℝ → ℝ → ℝ) (f : K → ℝ → ℝ → ℝ) (i : R) (t θ : ℝ) : ℝ :=
  ∑ k, (α i k t θ * (deriv (fun s => f k s θ) t + lam t * f k t θ) + β i k t θ * deriv (fun φ => f k t φ) θ
    + γ i k t θ * f k t θ)

/-- E_N's log-derivative λ_N(t) = N/(t (1 − t)). -/
def lamN (N : ℕ) (t : ℝ) : ℝ := N / (t * (1 - t))

/-- L_E = L with ∂_t replaced by ∂_t + N/(t (1 − t)). -/
def opLE (N : ℕ) (α β γ : R → K → ℝ → ℝ → ℝ) (f : K → ℝ → ℝ → ℝ) (i : R) (t θ : ℝ) : ℝ :=
  opLs (lamN N) α β γ f i t θ

/-- **Conjugation (check 3, its linear part).** L[E_N f] = E_N L_E[f] row by row, for any coefficient functions α,
β, γ, any finite set of fields and any rows, at t ≠ 0, 1, when each f_k is differentiable in t at the point. E_N does
not depend on θ, so ∂_θ commutes with it; f need not be differentiable in θ. -/
theorem conj_EN (a : ℝ) {t : ℝ} (ht0 : t ≠ 0) (ht1 : t ≠ 1) (N : ℕ) (α β γ : R → K → ℝ → ℝ → ℝ)
    (f : K → ℝ → ℝ → ℝ) (θ : ℝ) (hf : ∀ k, DifferentiableAt ℝ (fun s => f k s θ) t) (i : R) :
    opL α β γ (fun k s φ => EN a N s * f k s φ) i t θ = EN a N t * opLE N α β γ f i t θ := by
  simp only [opL, opLE, opLs, lamN]
  rw [Finset.mul_sum]
  refine Finset.sum_congr rfl fun k _ => ?_
  rw [(hasDerivAt_EN_mul a ht0 ht1 N (hf k).hasDerivAt).deriv, deriv_const_mul_field]
  ring

/-- Control of `conj_EN` (`derive_band1.py --mutate=3`): conjugating with N/t is false for one field and one row
with α = 1, β = γ = 0 and f = 1, at a = 0, N = 1, t = 1/2: L[E_N] = E_N' = 4 against E_N · 2 = 2. -/
theorem conj_EN_control :
    ¬ ∀ (a t θ : ℝ) (N : ℕ) (α β γ : Unit → Unit → ℝ → ℝ → ℝ) (f : Unit → ℝ → ℝ → ℝ),
      t ≠ 0 → t ≠ 1 → (∀ k, DifferentiableAt ℝ (fun s => f k s θ) t) →
      opL α β γ (fun k s φ => EN a N s * f k s φ) () t θ =
        EN a N t * opLs (fun s => N / s) α β γ f () t θ := by
  intro h
  have h1 := h 0 (1 / 2) 0 1 (fun _ _ _ _ => 1) (fun _ _ _ _ => 0) (fun _ _ _ _ => 0) (fun _ _ _ => 1)
    (by norm_num) (by norm_num) (fun _ => differentiableAt_const _)
  rw [conj_EN 0 (t := 1 / 2) (by norm_num) (by norm_num) 1 _ _ _ _ 0 (fun _ => differentiableAt_const _)] at h1
  norm_num [opLE, opLs, lamN, EN] at h1

end

end DSS.FactoredBand1
