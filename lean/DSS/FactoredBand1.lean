import Mathlib

/-!
# Band 1 of the factored Gundlach form (#1129's `hp/derive_band1.py`; #1133)

The horizon series of the Gundlach form in the Möbius variable t splits as Y = A_0 + E_N A_1 + E_N² A_2 + …, with the
fast factor E_N(t) = ((1 + a) t/(1 − t))^N and deg A_j < N (notes/FACTORED_FORM_S.md 2). This file proves the parts of
the split that `derive_band1.py` checks with sympy:

1. the log-derivative E_N'/E_N = N/(t (1 − t)) (its check 2), for natural N and, with `Real.rpow`, for real N;
2. the conjugation E_N L_E[f] = L[E_N f] (its check 3) for a first-order operator L in d/dt and d/dθ with arbitrary
   coefficient functions, where L_E is L with d/dt replaced by d/dt + N/(t (1 − t)); and the ε¹ part of a nonlinear
   first-order system along Y_0 + ε E_N f, which is E_N L_E[f] with L's coefficients read off the system's derivative;
   both for natural N and, on a > −1 and 0 < t < 1, for real N (`conj_ENr`, `eps_part_ENr`), as N = n/2 need not be
   an integer;
3. the split's map from A_1's coefficients b_i to E_N A_1's coefficients y_(N+j), and its inverse, for every N (its
   check 4 tries N = 2..7);
4. the corollary b_0 = y_N/(1 + a)^N.

The coefficients y_k of item 3 are those of a formal series, and `hasSum_ENps_mul` proves that they sum to
E_N(t) A_1(t) on |t| < 1, so they are E_N A_1's Taylor coefficients. Check 3's ε^k parts for k = 2..4 (E_N^k times
an E_N-free expression) and check 5 (the band-1 equation solved exactly at n = 12) stay in sympy.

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

/-- The first jet (g, ∂_t g, ∂_θ g) of fields g_k at (t, θ). -/
def jet (g : K → ℝ → ℝ → ℝ) (t θ : ℝ) : (K → ℝ) × (K → ℝ) × (K → ℝ) :=
  (fun k => g k t θ, fun k => deriv (fun s => g k s θ) t, fun k => deriv (fun φ => g k t φ) θ)

omit [Fintype K] in
/-- The jet is linear along Y_0 + ε g for fields differentiable at the point. -/
theorem jet_add_smul (Y0 g : K → ℝ → ℝ → ℝ) (t θ ε : ℝ)
    (hYt : ∀ k, DifferentiableAt ℝ (fun s => Y0 k s θ) t) (hYθ : ∀ k, DifferentiableAt ℝ (fun φ => Y0 k t φ) θ)
    (hgt : ∀ k, DifferentiableAt ℝ (fun s => g k s θ) t) (hgθ : ∀ k, DifferentiableAt ℝ (fun φ => g k t φ) θ) :
    jet (fun k s φ => Y0 k s φ + ε * g k s φ) t θ = jet Y0 t θ + ε • jet g t θ := by
  ext k
  · simp [jet]
  · simp only [jet, Prod.snd_add, Prod.fst_add, Prod.smul_snd, Prod.smul_fst, Pi.add_apply, Pi.smul_apply,
      smul_eq_mul]
    rw [deriv_fun_add (hYt k) ((hgt k).const_mul ε), deriv_const_mul _ (hgt k)]
  · simp only [jet, Prod.snd_add, Prod.smul_snd, Pi.add_apply, Pi.smul_apply, smul_eq_mul]
    rw [deriv_fun_add (hYθ k) ((hgθ k).const_mul ε), deriv_const_mul _ (hgθ k)]

/-- **The ε¹ part (check 3).** Let row i of a nonlinear first-order system be Φ_i of the first jet, with Fréchet
derivative Φ'_i at the background's jet. The ε-derivative at ε = 0 of Φ_i along Y_0 + ε E_N f is E_N L_E[f], where
L's coefficients are read off Φ'_i: α_ik = Φ'_i(0, e_k, 0), β_ik = Φ'_i(0, 0, e_k), γ_ik = Φ'_i(e_k, 0, 0). -/
theorem eps_part_EN [DecidableEq K] (a : ℝ) {t : ℝ} (ht0 : t ≠ 0) (ht1 : t ≠ 1) (N : ℕ) (θ : ℝ)
    (Φ : R → (K → ℝ) × (K → ℝ) × (K → ℝ) → ℝ) (Φ' : R → ((K → ℝ) × (K → ℝ) × (K → ℝ)) →L[ℝ] ℝ)
    (Y0 f : K → ℝ → ℝ → ℝ) (i : R) (hΦ : HasFDerivAt (Φ i) (Φ' i) (jet Y0 t θ))
    (hYt : ∀ k, DifferentiableAt ℝ (fun s => Y0 k s θ) t) (hYθ : ∀ k, DifferentiableAt ℝ (fun φ => Y0 k t φ) θ)
    (hft : ∀ k, DifferentiableAt ℝ (fun s => f k s θ) t) (hfθ : ∀ k, DifferentiableAt ℝ (fun φ => f k t φ) θ) :
    HasDerivAt (fun ε => Φ i (jet (fun k s φ => Y0 k s φ + ε * (EN a N s * f k s φ)) t θ))
      (EN a N t * opLE N (fun i k _ _ => Φ' i (0, Pi.single k 1, 0)) (fun i k _ _ => Φ' i (0, 0, Pi.single k 1))
        (fun i k _ _ => Φ' i (Pi.single k 1, 0, 0)) f i t θ) 0 := by
  have hgt : ∀ k, DifferentiableAt ℝ (fun s => EN a N s * f k s θ) t := fun k =>
    (hasDerivAt_EN_mul a ht0 ht1 N (hft k).hasDerivAt).differentiableAt
  have hgθ : ∀ k, DifferentiableAt ℝ (fun φ => EN a N t * f k t φ) θ := fun k => (hfθ k).const_mul _
  have hpath : HasDerivAt (fun ε : ℝ => jet Y0 t θ + ε • jet (fun k s φ => EN a N s * f k s φ) t θ)
      (jet (fun k s φ => EN a N s * f k s φ) t θ) 0 := by
    simpa using ((hasDerivAt_id (0 : ℝ)).smul_const (jet (fun k s φ => EN a N s * f k s φ) t θ)).const_add
      (jet Y0 t θ)
  have h := hΦ.comp_hasDerivAt_of_eq (x := 0) hpath (by simp)
  convert h using 1
  · funext ε
    exact congrArg (Φ i) (jet_add_smul Y0 (fun k s φ => EN a N s * f k s φ) t θ ε hYt hYθ hgt hgθ)
  rw [← conj_EN a ht0 ht1 N _ _ _ f θ hft i]
  have hv : jet (fun k s φ => EN a N s * f k s φ) t θ = ∑ k, ((EN a N t * f k t θ) •
      ((Pi.single k 1, 0, 0) : (K → ℝ) × (K → ℝ) × (K → ℝ))
      + deriv (fun s => EN a N s * f k s θ) t • ((0, Pi.single k 1, 0) : (K → ℝ) × (K → ℝ) × (K → ℝ))
      + deriv (fun φ => EN a N t * f k t φ) θ • ((0, 0, Pi.single k 1) : (K → ℝ) × (K → ℝ) × (K → ℝ))) := by
    ext j <;> simp [jet, Pi.single_apply, Prod.fst_sum, Prod.snd_sum, Finset.sum_apply]
  rw [hv, map_sum]
  simp only [opL, map_add, map_smul, smul_eq_mul]
  exact sum_congr rfl fun k _ => by ring

/-- Control of `eps_part_EN`: with N/t for N/(t (1 − t)) in L_E the ε¹ part is false for Φ(y, y_t, y_θ) = y_t (one
field, one row), Y_0 = 0 and f = 1, at a = 0, N = 1, t = 1/2 (4 against 2). -/
theorem eps_part_EN_control :
    ¬ ∀ (a t θ : ℝ) (N : ℕ) (Φ : Unit → (Unit → ℝ) × (Unit → ℝ) × (Unit → ℝ) → ℝ)
      (Φ' : Unit → ((Unit → ℝ) × (Unit → ℝ) × (Unit → ℝ)) →L[ℝ] ℝ) (Y0 f : Unit → ℝ → ℝ → ℝ),
      t ≠ 0 → t ≠ 1 → HasFDerivAt (Φ ()) (Φ' ()) (jet Y0 t θ) →
      (∀ k, DifferentiableAt ℝ (fun s => Y0 k s θ) t) → (∀ k, DifferentiableAt ℝ (fun φ => Y0 k t φ) θ) →
      (∀ k, DifferentiableAt ℝ (fun s => f k s θ) t) → (∀ k, DifferentiableAt ℝ (fun φ => f k t φ) θ) →
      HasDerivAt (fun ε => Φ () (jet (fun k s φ => Y0 k s φ + ε * (EN a N s * f k s φ)) t θ))
        (EN a N t * opLs (fun s => N / s) (fun i k _ _ => Φ' i (0, Pi.single k 1, 0))
          (fun i k _ _ => Φ' i (0, 0, Pi.single k 1)) (fun i k _ _ => Φ' i (Pi.single k 1, 0, 0)) f () t θ) 0 := by
  intro h
  let L : ((Unit → ℝ) × (Unit → ℝ) × (Unit → ℝ)) →L[ℝ] ℝ :=
    (ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Unit => ℝ) ()).comp
      ((ContinuousLinearMap.fst ℝ (Unit → ℝ) (Unit → ℝ)).comp
        (ContinuousLinearMap.snd ℝ (Unit → ℝ) ((Unit → ℝ) × (Unit → ℝ))))
  have h1 := h 0 (1 / 2) 0 1 (fun _ => L) (fun _ => L) (fun _ _ _ => 0) (fun _ _ _ => 1) (by norm_num)
    (by norm_num) L.hasFDerivAt (fun _ => differentiableAt_const _) (fun _ => differentiableAt_const _)
    (fun _ => differentiableAt_const _) (fun _ => differentiableAt_const _)
  have h2 := eps_part_EN 0 (t := 1 / 2) (by norm_num) (by norm_num) 1 0 (fun _ => L) (fun _ => L)
    (fun _ _ _ => 0) (fun _ _ _ => 1) () L.hasFDerivAt (fun _ => differentiableAt_const _)
    (fun _ => differentiableAt_const _) (fun _ => differentiableAt_const _) (fun _ => differentiableAt_const _)
  have := h1.unique h2
  norm_num [opLE, opLs, lamN, EN, L] at this

/-- The product rule with E_N's log-derivative for real N: (E_N f)' = E_N (f' + N/(t (1 − t)) f). -/
theorem hasDerivAt_ENr_mul {a t : ℝ} (ha : -1 < a) (ht0 : 0 < t) (ht1 : t < 1) (N : ℝ) {f : ℝ → ℝ} {f' : ℝ}
    (hf : HasDerivAt f f' t) :
    HasDerivAt (fun s => ENr a N s * f s) (ENr a N t * (f' + N / (t * (1 - t)) * f t)) t := by
  have h := (hasDerivAt_ENr ha ht0 ht1 N).fun_mul hf
  convert h using 1
  ring

/-- **Conjugation (check 3), real N** (N = n/2 need not be an integer): L[E_N f] = E_N L_E[f] row by row, on a > −1
and 0 < t < 1, for any coefficient functions and fields differentiable in t at the point. -/
theorem conj_ENr {a t : ℝ} (ha : -1 < a) (ht0 : 0 < t) (ht1 : t < 1) (N : ℝ) (α β γ : R → K → ℝ → ℝ → ℝ)
    (f : K → ℝ → ℝ → ℝ) (θ : ℝ) (hf : ∀ k, DifferentiableAt ℝ (fun s => f k s θ) t) (i : R) :
    opL α β γ (fun k s φ => ENr a N s * f k s φ) i t θ
      = ENr a N t * opLs (fun s => N / (s * (1 - s))) α β γ f i t θ := by
  simp only [opL, opLs]
  rw [Finset.mul_sum]
  refine Finset.sum_congr rfl fun k _ => ?_
  rw [(hasDerivAt_ENr_mul ha ht0 ht1 N (hf k).hasDerivAt).deriv, deriv_const_mul_field]
  ring

/-- Control of `conj_ENr`: conjugating with N/t is false at a = 0, N = 1, t = 1/2, as in `conj_EN_control`. -/
theorem conj_ENr_control :
    ¬ ∀ (a t θ N : ℝ) (α β γ : Unit → Unit → ℝ → ℝ → ℝ) (f : Unit → ℝ → ℝ → ℝ),
      -1 < a → 0 < t → t < 1 → (∀ k, DifferentiableAt ℝ (fun s => f k s θ) t) →
      opL α β γ (fun k s φ => ENr a N s * f k s φ) () t θ =
        ENr a N t * opLs (fun s => N / s) α β γ f () t θ := by
  intro h
  have h1 := h 0 (1 / 2) 0 1 (fun _ _ _ _ => 1) (fun _ _ _ _ => 0) (fun _ _ _ _ => 0) (fun _ _ _ => 1)
    (by norm_num) (by norm_num) (by norm_num) (fun _ => differentiableAt_const _)
  rw [conj_ENr (a := 0) (t := 1 / 2) (by norm_num) (by norm_num) (by norm_num) 1 _ _ _ _ 0
    (fun _ => differentiableAt_const _)] at h1
  norm_num [opLs, ENr] at h1

/-- **The ε¹ part (check 3), real N** (N = n/2 need not be an integer), on a > −1 and 0 < t < 1. As
`eps_part_EN`: let row i of a nonlinear first-order system be Φ_i of the first jet, with Fréchet
derivative Φ'_i at the background's jet. The ε-derivative at ε = 0 of Φ_i along Y_0 + ε E_N f is E_N L_E[f], where
L's coefficients are read off Φ'_i: α_ik = Φ'_i(0, e_k, 0), β_ik = Φ'_i(0, 0, e_k), γ_ik = Φ'_i(e_k, 0, 0). -/
theorem eps_part_ENr [DecidableEq K] {a t : ℝ} (ha : -1 < a) (ht0 : 0 < t) (ht1 : t < 1) (N : ℝ) (θ : ℝ)
    (Φ : R → (K → ℝ) × (K → ℝ) × (K → ℝ) → ℝ) (Φ' : R → ((K → ℝ) × (K → ℝ) × (K → ℝ)) →L[ℝ] ℝ)
    (Y0 f : K → ℝ → ℝ → ℝ) (i : R) (hΦ : HasFDerivAt (Φ i) (Φ' i) (jet Y0 t θ))
    (hYt : ∀ k, DifferentiableAt ℝ (fun s => Y0 k s θ) t) (hYθ : ∀ k, DifferentiableAt ℝ (fun φ => Y0 k t φ) θ)
    (hft : ∀ k, DifferentiableAt ℝ (fun s => f k s θ) t) (hfθ : ∀ k, DifferentiableAt ℝ (fun φ => f k t φ) θ) :
    HasDerivAt (fun ε => Φ i (jet (fun k s φ => Y0 k s φ + ε * (ENr a N s * f k s φ)) t θ))
      (ENr a N t * opLs (fun s => N / (s * (1 - s))) (fun i k _ _ => Φ' i (0, Pi.single k 1, 0)) (fun i k _ _ => Φ' i (0, 0, Pi.single k 1))
        (fun i k _ _ => Φ' i (Pi.single k 1, 0, 0)) f i t θ) 0 := by
  have hgt : ∀ k, DifferentiableAt ℝ (fun s => ENr a N s * f k s θ) t := fun k =>
    (hasDerivAt_ENr_mul ha ht0 ht1 N (hft k).hasDerivAt).differentiableAt
  have hgθ : ∀ k, DifferentiableAt ℝ (fun φ => ENr a N t * f k t φ) θ := fun k => (hfθ k).const_mul _
  have hpath : HasDerivAt (fun ε : ℝ => jet Y0 t θ + ε • jet (fun k s φ => ENr a N s * f k s φ) t θ)
      (jet (fun k s φ => ENr a N s * f k s φ) t θ) 0 := by
    simpa using ((hasDerivAt_id (0 : ℝ)).smul_const (jet (fun k s φ => ENr a N s * f k s φ) t θ)).const_add
      (jet Y0 t θ)
  have h := hΦ.comp_hasDerivAt_of_eq (x := 0) hpath (by simp)
  convert h using 1
  · funext ε
    exact congrArg (Φ i) (jet_add_smul Y0 (fun k s φ => ENr a N s * f k s φ) t θ ε hYt hYθ hgt hgθ)
  rw [← conj_ENr ha ht0 ht1 N _ _ _ f θ hft i]
  have hv : jet (fun k s φ => ENr a N s * f k s φ) t θ = ∑ k, ((ENr a N t * f k t θ) •
      ((Pi.single k 1, 0, 0) : (K → ℝ) × (K → ℝ) × (K → ℝ))
      + deriv (fun s => ENr a N s * f k s θ) t • ((0, Pi.single k 1, 0) : (K → ℝ) × (K → ℝ) × (K → ℝ))
      + deriv (fun φ => ENr a N t * f k t φ) θ • ((0, 0, Pi.single k 1) : (K → ℝ) × (K → ℝ) × (K → ℝ))) := by
    ext j <;> simp [jet, Pi.single_apply, Prod.fst_sum, Prod.snd_sum, Finset.sum_apply]
  rw [hv, map_sum]
  simp only [opL, map_add, map_smul, smul_eq_mul]
  exact sum_congr rfl fun k _ => by ring

/-- Control of `eps_part_ENr`, as `eps_part_EN_control`: with N/t for N/(t (1 − t)) in L_E the ε¹ part is false for Φ(y, y_t, y_θ) = y_t (one
field, one row), Y_0 = 0 and f = 1, at a = 0, N = 1, t = 1/2 (4 against 2). -/
theorem eps_part_ENr_control :
    ¬ ∀ (a t θ N : ℝ) (Φ : Unit → (Unit → ℝ) × (Unit → ℝ) × (Unit → ℝ) → ℝ)
      (Φ' : Unit → ((Unit → ℝ) × (Unit → ℝ) × (Unit → ℝ)) →L[ℝ] ℝ) (Y0 f : Unit → ℝ → ℝ → ℝ),
      -1 < a → 0 < t → t < 1 → HasFDerivAt (Φ ()) (Φ' ()) (jet Y0 t θ) →
      (∀ k, DifferentiableAt ℝ (fun s => Y0 k s θ) t) → (∀ k, DifferentiableAt ℝ (fun φ => Y0 k t φ) θ) →
      (∀ k, DifferentiableAt ℝ (fun s => f k s θ) t) → (∀ k, DifferentiableAt ℝ (fun φ => f k t φ) θ) →
      HasDerivAt (fun ε => Φ () (jet (fun k s φ => Y0 k s φ + ε * (ENr a N s * f k s φ)) t θ))
        (ENr a N t * opLs (fun s => N / s) (fun i k _ _ => Φ' i (0, Pi.single k 1, 0))
          (fun i k _ _ => Φ' i (0, 0, Pi.single k 1)) (fun i k _ _ => Φ' i (Pi.single k 1, 0, 0)) f () t θ) 0 := by
  intro h
  let L : ((Unit → ℝ) × (Unit → ℝ) × (Unit → ℝ)) →L[ℝ] ℝ :=
    (ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Unit => ℝ) ()).comp
      ((ContinuousLinearMap.fst ℝ (Unit → ℝ) (Unit → ℝ)).comp
        (ContinuousLinearMap.snd ℝ (Unit → ℝ) ((Unit → ℝ) × (Unit → ℝ))))
  have h1 := h 0 (1 / 2) 0 1 (fun _ => L) (fun _ => L) (fun _ _ _ => 0) (fun _ _ _ => 1) (by norm_num)
    (by norm_num) (by norm_num) L.hasFDerivAt (fun _ => differentiableAt_const _) (fun _ => differentiableAt_const _)
    (fun _ => differentiableAt_const _) (fun _ => differentiableAt_const _)
  have h2 := eps_part_ENr (a := 0) (t := 1 / 2) (by norm_num) (by norm_num) (by norm_num) 1 0 (fun _ => L) (fun _ => L)
    (fun _ _ _ => 0) (fun _ _ _ => 1) () L.hasFDerivAt (fun _ => differentiableAt_const _)
    (fun _ => differentiableAt_const _) (fun _ => differentiableAt_const _) (fun _ => differentiableAt_const _)
  have := h1.unique h2
  norm_num [opLs, ENr, L] at this

/-! ## 3. The split's binomial map and its inverse, for every N -/

/-- The split's map from A_1's coefficients b to E_N A_1's coefficients past the gap:
y_(N+j) = (1 + a)^N Σ_(i ≤ j) b_i C(N + j − i − 1, j − i), with ℕ subtraction as in `derive_band1.py`. -/
def splitY (a : ℝ) (N : ℕ) (b : ℕ → ℝ) (j : ℕ) : ℝ :=
  (1 + a) ^ N * ∑ i ∈ range (j + 1), b i * ((N + j - i - 1).choose (j - i) : ℝ)

/-- Its inverse on z_j = y_(N+j): b_j = (1 + a)^(−N) Σ_(l ≤ j) (−1)^l C(N, l) z_(j−l). -/
def splitB (a : ℝ) (N : ℕ) (z : ℕ → ℝ) (j : ℕ) : ℝ :=
  ((1 + a) ^ N)⁻¹ * ∑ l ∈ range (j + 1), (-1) ^ l * (N.choose l : ℝ) * z (j - l)

/-- The series of (1 − t)^(−N) has coefficients C(N + n − 1, n) for every N (for N = 0, 1 at n = 0 and 0 after). -/
theorem coeff_invOneSubPow (N n : ℕ) :
    coeff n (invOneSubPow ℝ N).val = ((N + n - 1).choose n : ℝ) := by
  cases N with
  | zero =>
    rcases n with _ | n
    · simp [invOneSubPow_zero]
    · simp [invOneSubPow_zero, coeff_one]
  | succ d =>
    rw [invOneSubPow_val_succ_eq_mk_add_choose, coeff_mk, show d + 1 + n - 1 = d + n by omega,
      Nat.choose_symm_add]

/-- (1 − t)^N has coefficients (−1)^l C(N, l). -/
theorem coeff_one_sub_X_pow (N l : ℕ) : coeff l ((1 - X : ℝ⟦X⟧) ^ N) = (-1) ^ l * (N.choose l : ℝ) := by
  have h1 : (1 - X : ℝ⟦X⟧) ^ N = rescale (-1 : ℝ) ((1 + X) ^ N) := by
    rw [map_pow, map_add, map_one, rescale_neg_one_X, sub_eq_add_neg]
  have h2 : (1 + X : ℝ⟦X⟧) ^ N = (((1 : Polynomial ℝ) + Polynomial.X) ^ N : Polynomial ℝ) := by simp
  rw [h1, coeff_rescale, h2, Polynomial.coeff_coe, Polynomial.coeff_one_add_X_pow]

/-- The map is multiplication by (1 + a)^N (1 − t)^(−N). -/
theorem splitY_eq_coeff (a : ℝ) (N : ℕ) (b : ℕ → ℝ) (j : ℕ) :
    splitY a N b j = coeff j (C ((1 + a) ^ N) * (PowerSeries.mk b * (invOneSubPow ℝ N).val)) := by
  rw [coeff_C_mul, coeff_mul, Finset.Nat.sum_antidiagonal_eq_sum_range_succ_mk]
  simp only [splitY, coeff_mk, coeff_invOneSubPow]
  congr 1
  refine sum_congr rfl fun i hi => ?_
  rw [show N + j - i - 1 = N + (j - i) - 1 by have := mem_range.mp hi; omega]

/-- The inverse is multiplication by (1 + a)^(−N) (1 − t)^N. -/
theorem splitB_eq_coeff (a : ℝ) (N : ℕ) (z : ℕ → ℝ) (j : ℕ) :
    splitB a N z j = coeff j (C ((1 + a) ^ N)⁻¹ * ((1 - X : ℝ⟦X⟧) ^ N * PowerSeries.mk z)) := by
  rw [coeff_C_mul, coeff_mul, Finset.Nat.sum_antidiagonal_eq_sum_range_succ_mk]
  simp only [splitB, coeff_mk, coeff_one_sub_X_pow]

theorem one_sub_X_pow_mul_inv (N : ℕ) : (1 - X : ℝ⟦X⟧) ^ N * (invOneSubPow ℝ N).val = 1 := by
  rw [← invOneSubPow_inv_eq_one_sub_pow]
  exact (invOneSubPow ℝ N).inv_val

theorem C_inv_mul_C {c : ℝ} (hc : c ≠ 0) : C c⁻¹ * C c = (1 : ℝ⟦X⟧) := by
  rw [← map_mul, inv_mul_cancel₀ hc, map_one]

/-- **The inverse undoes the map (check 4), for every N:** b_j = (1 + a)^(−N) Σ_(l ≤ j) (−1)^l C(N, l) y_(N+j−l)
when y_(N+j) = (1 + a)^N Σ_(i ≤ j) b_i C(N + j − i − 1, j − i), for a ≠ −1. -/
theorem splitB_splitY {a : ℝ} (ha : 1 + a ≠ 0) (N : ℕ) (b : ℕ → ℝ) : splitB a N (splitY a N b) = b := by
  funext j
  have hm : PowerSeries.mk (splitY a N b) = C ((1 + a) ^ N) * (PowerSeries.mk b * (invOneSubPow ℝ N).val) := by
    ext n; rw [coeff_mk, splitY_eq_coeff]
  rw [splitB_eq_coeff, hm,
    show C ((1 + a) ^ N)⁻¹ * ((1 - X) ^ N * (C ((1 + a) ^ N) * (PowerSeries.mk b * (invOneSubPow ℝ N).val)))
      = C ((1 + a) ^ N)⁻¹ * C ((1 + a) ^ N) * ((1 - X) ^ N * (invOneSubPow ℝ N).val) * PowerSeries.mk b by ring,
    C_inv_mul_C (pow_ne_zero N ha), one_sub_X_pow_mul_inv, one_mul, one_mul, coeff_mk]

/-- **The map undoes the inverse (check 4), for every N:** the two maps are mutually inverse bijections of
sequences. -/
theorem splitY_splitB {a : ℝ} (ha : 1 + a ≠ 0) (N : ℕ) (z : ℕ → ℝ) : splitY a N (splitB a N z) = z := by
  funext j
  have hm : PowerSeries.mk (splitB a N z) = C ((1 + a) ^ N)⁻¹ * ((1 - X) ^ N * PowerSeries.mk z) := by
    ext n; rw [coeff_mk, splitB_eq_coeff]
  rw [splitY_eq_coeff, hm,
    show C ((1 + a) ^ N) * (C ((1 + a) ^ N)⁻¹ * ((1 - X) ^ N * PowerSeries.mk z) * (invOneSubPow ℝ N).val)
      = C ((1 + a) ^ N)⁻¹ * C ((1 + a) ^ N) * ((1 - X) ^ N * (invOneSubPow ℝ N).val) * PowerSeries.mk z by ring,
    C_inv_mul_C (pow_ne_zero N ha), one_sub_X_pow_mul_inv, one_mul, one_mul, coeff_mk]

/-- The formal series of the Möbius ratio (1 + a) t/(1 − t) = (1 + a)(t + t² + …). -/
def ratioPS (a : ℝ) : ℝ⟦X⟧ := C (1 + a) * X * PowerSeries.mk 1

/-- E_N's formal series ((1 + a) t/(1 − t))^N. -/
def ENps (a : ℝ) (N : ℕ) : ℝ⟦X⟧ := ratioPS a ^ N

theorem ENps_eq (a : ℝ) (N : ℕ) : ENps a N = C ((1 + a) ^ N) * X ^ N * (invOneSubPow ℝ N).val := by
  unfold ENps ratioPS
  rw [mul_pow, mul_pow, map_pow]
  congr 1
  cases N with
  | zero => simp [invOneSubPow_zero]
  | succ d => rw [mk_one_pow_eq_mk_choose_add, invOneSubPow_val_succ_eq_mk_add_choose]

/-- E_N A_1's coefficients: zero below N, and `splitY` past the gap. -/
theorem coeff_ENps_mul (a : ℝ) (N : ℕ) (b : ℕ → ℝ) (k : ℕ) :
    coeff k (ENps a N * PowerSeries.mk b) = if N ≤ k then splitY a N b (k - N) else 0 := by
  rw [ENps_eq, show C ((1 + a) ^ N) * X ^ N * (invOneSubPow ℝ N).val * PowerSeries.mk b
      = X ^ N * (C ((1 + a) ^ N) * (PowerSeries.mk b * (invOneSubPow ℝ N).val)) by ring,
    coeff_X_pow_mul', splitY_eq_coeff]

/-- **The split's gap (check 4), for every N.** With A_1 = Σ b_i t^i and y_k the coefficients of E_N A_1:
y_k = 0 for k < N. -/
theorem split_gap (a : ℝ) (N : ℕ) (b : ℕ → ℝ) {k : ℕ} (hk : k < N) :
    coeff k (ENps a N * PowerSeries.mk b) = 0 := by
  rw [coeff_ENps_mul]
  simp [show ¬ N ≤ k by omega]

/-- **The split's map (check 4), for every N:** y_(N+j) = (1 + a)^N Σ_(i ≤ j) b_i C(N + j − i − 1, j − i). -/
theorem split_map (a : ℝ) (N : ℕ) (b : ℕ → ℝ) (j : ℕ) :
    coeff (N + j) (ENps a N * PowerSeries.mk b) =
      (1 + a) ^ N * ∑ i ∈ range (j + 1), b i * ((N + j - i - 1).choose (j - i) : ℝ) := by
  rw [coeff_ENps_mul]
  simp only [Nat.le_add_right, ↓reduceIte, Nat.add_sub_cancel_left]
  rfl

/-- **The split's inverse (check 4), for every N:** b_j = (1 + a)^(−N) Σ_(l ≤ j) (−1)^l C(N, l) y_(N+j−l), with y the
coefficients of E_N A_1, for a ≠ −1. -/
theorem split_inv {a : ℝ} (ha : 1 + a ≠ 0) (N : ℕ) (b : ℕ → ℝ) (j : ℕ) :
    b j = ((1 + a) ^ N)⁻¹ * ∑ l ∈ range (j + 1),
      (-1) ^ l * (N.choose l : ℝ) * coeff (N + j - l) (ENps a N * PowerSeries.mk b) := by
  conv_lhs => rw [← splitB_splitY ha N b]
  unfold splitB
  congr 1
  refine sum_congr rfl fun l hl => ?_
  rw [show N + j - l = N + (j - l) by have := mem_range.mp hl; omega, split_map]
  rfl

/-- **Every y vanishing below N is E_N A_1 for one A_1 (check 4), for every N:** the b given by the inverse
reproduces y. With `split_inv`, b ↦ y is a bijection onto the sequences that vanish below N. -/
theorem split_onto {a : ℝ} (ha : 1 + a ≠ 0) (N : ℕ) (y : ℕ → ℝ) (hy : ∀ k < N, y k = 0) (k : ℕ) :
    coeff k (ENps a N * PowerSeries.mk (fun j => ((1 + a) ^ N)⁻¹ * ∑ l ∈ range (j + 1),
      (-1) ^ l * (N.choose l : ℝ) * y (N + j - l))) = y k := by
  have hb : (fun j => ((1 + a) ^ N)⁻¹ * ∑ l ∈ range (j + 1), (-1) ^ l * (N.choose l : ℝ) * y (N + j - l))
      = splitB a N (fun j => y (N + j)) := by
    funext j
    unfold splitB
    congr 1
    refine sum_congr rfl fun l hl => ?_
    rw [show N + j - l = N + (j - l) by have := mem_range.mp hl; omega]
  rw [hb, coeff_ENps_mul]
  split_ifs with h
  · rw [splitY_splitB ha]
    congr 1
    omega
  · exact (hy k (by omega)).symm

/-! ## The formal coefficients are E_N A_1's Taylor coefficients -/

/-- (1 − t)^(−N)'s formal series sums to 1/(1 − t)^N on |t| < 1. -/
theorem hasSum_invOneSubPow (N : ℕ) {t : ℝ} (ht : |t| < 1) :
    HasSum (fun n => coeff n (invOneSubPow ℝ N).val * t ^ n) (1 / (1 - t) ^ N) := by
  cases N with
  | zero =>
    convert hasSum_ite_eq 0 (1 : ℝ) using 1
    · funext n
      rcases n with _ | n <;> simp [invOneSubPow_zero, coeff_one]
    · simp
  | succ d =>
    have h := hasSum_choose_mul_geometric_of_norm_lt_one d (r := t) (by rwa [Real.norm_eq_abs])
    convert h using 1
    funext n
    rw [invOneSubPow_val_succ_eq_mk_add_choose, coeff_mk, add_comm d n]

/-- Multiplying a series by X^m multiplies its sum by t^m. -/
theorem hasSum_X_pow_mul {P : ℝ⟦X⟧} {t s : ℝ} (m : ℕ) (h : HasSum (fun n => coeff n P * t ^ n) s) :
    HasSum (fun n => coeff n (X ^ m * P) * t ^ n) (t ^ m * s) := by
  rw [← hasSum_nat_add_iff' m]
  have h0 : ∑ i ∈ range m, coeff i (X ^ m * P) * t ^ i = 0 :=
    sum_eq_zero fun i hi => by
      have := mem_range.mp hi
      simp [coeff_X_pow_mul', show ¬ m ≤ i by omega]
  rw [h0, sub_zero]
  convert h.mul_left (t ^ m) using 1
  funext n
  rw [coeff_X_pow_mul, pow_add]
  ring

/-- **The y_k are E_N A_1's Taylor coefficients.** For A_1(t) = Σ_(i<M) b_i t^i and |t| < 1, the coefficients of
`ENps a N * mk b` (`split_gap`, `split_map`) sum to E_N(t) A_1(t), with `EN` the function of item 1. -/
theorem hasSum_ENps_mul (a : ℝ) (N : ℕ) {b : ℕ → ℝ} {M : ℕ} (hb : ∀ i, M ≤ i → b i = 0) {t : ℝ}
    (ht : |t| < 1) :
    HasSum (fun k => coeff k (ENps a N * PowerSeries.mk b) * t ^ k) (EN a N t * ∑ i ∈ range M, b i * t ^ i) := by
  have hmk : PowerSeries.mk b = ∑ i ∈ range M, C (b i) * X ^ i := by
    ext k
    rw [coeff_mk, map_sum]
    simp only [coeff_C_mul, coeff_X_pow, mul_ite, mul_one, mul_zero, sum_ite_eq, mem_range]
    split_ifs with h
    · rfl
    · exact hb k (by omega)
  have hterm : ∀ i ∈ range M, HasSum
      (fun k => (1 + a) ^ N * b i * (coeff k (X ^ (N + i) * (invOneSubPow ℝ N).val) * t ^ k))
      ((1 + a) ^ N * b i * (t ^ (N + i) * (1 / (1 - t) ^ N))) :=
    fun i _ => (hasSum_X_pow_mul (N + i) (hasSum_invOneSubPow N ht)).mul_left _
  have h1t : 1 - t ≠ 0 := by
    have := (abs_lt.mp ht).2
    linarith
  convert hasSum_sum hterm using 1
  · funext k
    rw [ENps_eq, hmk, mul_sum, map_sum, sum_mul]
    refine sum_congr rfl fun i _ => ?_
    rw [show C ((1 + a) ^ N) * X ^ N * (invOneSubPow ℝ N).val * (C (b i) * X ^ i)
        = C ((1 + a) ^ N * b i) * (X ^ (N + i) * (invOneSubPow ℝ N).val) by rw [map_mul, pow_add]; ring,
      coeff_C_mul]
    ring
  · rw [mul_sum]
    refine sum_congr rfl fun i _ => ?_
    unfold EN
    rw [div_pow, mul_pow, pow_add]
    field_simp

/-- Control of `hasSum_ENps_mul`: the series does not sum to ((1 + a) t)^N A_1 (the Möbius factor dropped) at a = 0,
N = 1, A_1 = 1, t = 1/2 (E_N = 1 against 1/2). -/
theorem hasSum_ENps_mul_control :
    ¬ ∀ (a : ℝ) (N : ℕ) (b : ℕ → ℝ) (M : ℕ), (∀ i, M ≤ i → b i = 0) → ∀ t : ℝ, |t| < 1 →
      HasSum (fun k => coeff k (ENps a N * PowerSeries.mk b) * t ^ k)
        (((1 + a) * t) ^ N * ∑ i ∈ range M, b i * t ^ i) := by
  intro h
  have hb : ∀ i, 1 ≤ i → (fun j : ℕ => if j = 0 then (1 : ℝ) else 0) i = 0 := fun i hi => by
    simp only [ite_eq_right_iff]
    intro h0
    omega
  have ht : |(1 / 2 : ℝ)| < 1 := by
    rw [abs_of_pos (by norm_num)]
    norm_num
  have := (h 0 1 _ 1 hb (1 / 2) ht).unique (hasSum_ENps_mul 0 1 hb ht)
  norm_num [EN] at this

/-! ## 4. The corollary b_0 = y_N/(1 + a)^N -/

/-- **Corollary:** A_1's constant term is E_N A_1's first coefficient past the gap over (1 + a)^N. -/
theorem split_b0 {a : ℝ} (ha : 1 + a ≠ 0) (N : ℕ) (b : ℕ → ℝ) :
    b 0 = coeff N (ENps a N * PowerSeries.mk b) / (1 + a) ^ N := by
  rw [split_inv ha N b 0]
  simp [div_eq_inv_mul]

/-! ## Controls of items 3 and 4 -/

/-- Control of `split_map` (`derive_band1.py --mutate=4`): with (1 + a)^(N − 1) for (1 + a)^N the map is false at
a = 1, N = 1, b = 1, j = 0 (y_1 = 2 against 1). -/
theorem split_map_control_pow :
    ¬ ∀ (a : ℝ) (N : ℕ) (b : ℕ → ℝ) (j : ℕ), coeff (N + j) (ENps a N * PowerSeries.mk b) =
      (1 + a) ^ (N - 1) * ∑ i ∈ range (j + 1), b i * ((N + j - i - 1).choose (j - i) : ℝ) := by
  intro h
  have h1 := h 1 1 (fun _ => 1) 0
  rw [split_map] at h1
  norm_num at h1

/-- Control of `split_map`: with the binomial's top index shifted, C(N + j − i, j − i), the map is false at
a = 0, N = 1, b = 1, j = 1 (y_2 = 2 against 3). -/
theorem split_map_control_binom :
    ¬ ∀ (a : ℝ) (N : ℕ) (b : ℕ → ℝ) (j : ℕ), coeff (N + j) (ENps a N * PowerSeries.mk b) =
      (1 + a) ^ N * ∑ i ∈ range (j + 1), b i * ((N + j - i).choose (j - i) : ℝ) := by
  intro h
  have h1 := h 0 1 (fun _ => 1) 1
  rw [split_map] at h1
  norm_num [Finset.sum_range_succ] at h1

/-- Control of `split_inv`: with the sign (−1)^l dropped the inverse is false at a = 0, N = 1, b = 1, j = 1
(b_1 = y_2 − y_1 = 1 against y_2 + y_1 = 3). -/
theorem split_inv_control_sign :
    ¬ ∀ (a : ℝ) (N : ℕ) (b : ℕ → ℝ) (j : ℕ), 1 + a ≠ 0 →
      b j = ((1 + a) ^ N)⁻¹ * ∑ l ∈ range (j + 1),
        (N.choose l : ℝ) * coeff (N + j - l) (ENps a N * PowerSeries.mk b) := by
  intro h
  have h1 := h 0 1 (fun _ => 1) 1 (by norm_num)
  rw [Finset.sum_range_succ, Finset.sum_range_one, show 1 + 1 - 1 = 1 + 0 by rfl,
    show 1 + 1 - 0 = 1 + 1 by rfl, split_map, split_map]
    at h1
  norm_num [Finset.sum_range_succ] at h1

/-- Control of `split_b0`: with (1 + a)^(N − 1) the corollary is false at a = 1, N = 1, b = 1 (b_0 = 1 against
y_1 = 2). -/
theorem split_b0_control :
    ¬ ∀ (a : ℝ) (N : ℕ) (b : ℕ → ℝ), 1 + a ≠ 0 →
      b 0 = coeff N (ENps a N * PowerSeries.mk b) / (1 + a) ^ (N - 1) := by
  intro h
  have h1 := h 1 1 (fun _ => 1) (by norm_num)
  rw [show (1 : ℕ) = 1 + 0 by rfl, split_map] at h1
  norm_num at h1

end

end DSS.FactoredBand1
