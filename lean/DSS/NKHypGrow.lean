import DSS.NKWideB
import DSS.NKWideDelta
import DSS.NKWideTau2

/-!
# `grow` (nk_point.py:167): the norms of the fields at every `(Y′, ω′, e′)` in reach (proof/A_all.md §7; #1329, leanhyp)

Docstring is completed at the end of the file.
-/

set_option linter.unusedSectionVars false

namespace DSS.NKHypGrow

open DSS.NKAlgebra DSS.NKWide DSS.NKWideColumn DSS.NKWideTau DSS.NKWideB DSS.NKWideDelta DSS.NKComplexE DSS.NKFieldWF Filter Topology

variable {ρ : ℝ} [Fact (0 < ρ)]

section Pair

variable {r σ : ℝ}

/-- `f` has weighted size `α` and `f′` differs from it by at most `Δ`. -/
def Pair (r σ α Δ : ℝ) (f f' : S ρ) : Prop := Bd (uW r σ) α f ∧ Bd (uW r σ) Δ (f' - f)

theorem bd_one {r : ℝ} (σ : ℝ) : Bd (uW r σ) 1 (1 : S ρ) := by
  classical
  intro F
  have hk : ∀ q : Idx, Alg.coef q (1 : S ρ) = if ((0 : ℕ), (0 : ℤ)) = q then 1 else 0 := by
    intro q
    have h1 : (((1 : Fin1 (wt ρ 0)) : Alg (wt ρ 0))) = (1 : S ρ) := rfl
    rw [← h1, Alg.coef_coe, Fin1.one_eq]
    simp [Finsupp.single_apply]
    rfl
  simp only [hk]
  have hv : uW r σ ((0 : ℕ), (0 : ℤ)) = 1 := by simp [uW]
  calc ∑ q ∈ F, ‖(if ((0 : ℕ), (0 : ℤ)) = q then (1 : ℂ) else 0)‖ * uW r σ q ≤
        ∑ q ∈ F, (if ((0 : ℕ), (0 : ℤ)) = q then uW r σ q else 0) := by
        refine Finset.sum_le_sum fun q _ => ?_
        split_ifs <;> simp
    _ ≤ 1 := by
        rw [Finset.sum_ite_eq]
        split_ifs
        · rw [hv]
        · exact zero_le_one

theorem Pair.upper (hr : 0 < r) {α Δ : ℝ} {f f' : S ρ} (h : Pair r σ α Δ f f') :
    Bd (uW r σ) (α + Δ) f' := by
  have := h.1.add (uW_nonneg hr.le σ) h.2
  simpa using this

theorem Pair.of_bd {α α' Δ : ℝ} {f f' : S ρ} (h : Pair r σ α Δ f f') (h' : Bd (uW r σ) α' f) : Pair r σ α' Δ f f' :=
  ⟨h', h.2⟩

theorem Pair.mono {α α' Δ Δ' : ℝ} {f f' : S ρ} (h : Pair r σ α Δ f f') (ha : α ≤ α') (hd : Δ ≤ Δ') :
    Pair r σ α' Δ' f f' := ⟨h.1.mono_C ha, h.2.mono_C hd⟩

theorem Pair.refl {α : ℝ} {f : S ρ} (h : Bd (uW r σ) α f) : Pair r σ α 0 f f := ⟨h, by simpa using Bd.zero (v := uW r σ) (le_refl (0 : ℝ))⟩

theorem Pair.add (hr : 0 < r) {α₁ Δ₁ α₂ Δ₂ : ℝ} {f f' g g' : S ρ} (h1 : Pair r σ α₁ Δ₁ f f') (h2 : Pair r σ α₂ Δ₂ g g') :
    Pair r σ (α₁ + α₂) (Δ₁ + Δ₂) (f + g) (f' + g') := by
  refine ⟨h1.1.add (uW_nonneg hr.le σ) h2.1, ?_⟩
  have := h1.2.add (uW_nonneg hr.le σ) h2.2
  have e : f' + g' - (f + g) = (f' - f) + (g' - g) := by abel
  rw [e]; exact this

theorem Pair.sub (hr : 0 < r) {α₁ Δ₁ α₂ Δ₂ : ℝ} {f f' g g' : S ρ} (h1 : Pair r σ α₁ Δ₁ f f') (h2 : Pair r σ α₂ Δ₂ g g') :
    Pair r σ (α₁ + α₂) (Δ₁ + Δ₂) (f - g) (f' - g') := by
  refine ⟨h1.1.sub (uW_nonneg hr.le σ) h2.1, ?_⟩
  have := h1.2.sub (uW_nonneg hr.le σ) h2.2
  have e : f' - g' - (f - g) = (f' - f) - (g' - g) := by abel
  rw [e]; exact this

theorem Pair.mul (hr : 0 < r) (hσ : 0 ≤ σ) {α₁ Δ₁ α₂ Δ₂ : ℝ} {f f' g g' : S ρ} (h1 : Pair r σ α₁ Δ₁ f f')
    (h2 : Pair r σ α₂ Δ₂ g g') :
    Pair r σ (α₁ * α₂) ((α₁ + Δ₁) * (α₂ + Δ₂) - α₁ * α₂) (f * g) (f' * g') := by
  have hn := uW_nonneg hr.le σ
  have hm : ∀ p q, uW r σ (p + q) ≤ uW r σ p * uW r σ q := fun p q => uW_add hr.le hσ p q
  refine ⟨Bd.mul1 hn hn hm h1.1 h2.1, ?_⟩
  have e1 : f' * g' - f * g = (f' - f) * g' + f * (g' - g) := by ring
  have b1 := Bd.mul1 hn hn hm h1.2 (h2.upper hr)
  have b2 := Bd.mul1 hn hn hm h1.1 h2.2
  rw [e1]
  refine (b1.add hn b2).mono_C (le_of_eq ?_)
  ring

theorem Pair.smul (hr : 0 < r) {α Δ αa Δa : ℝ} {f f' : S ρ} (h : Pair r σ α Δ f f') {a a' : ℂ} (ha : ‖a‖ ≤ αa)
    (ha' : ‖a' - a‖ ≤ Δa) :
    Pair r σ (αa * α) ((αa + Δa) * (α + Δ) - αa * α) (a • f) (a' • f') := by
  have hn := uW_nonneg hr.le σ
  have hα : 0 ≤ α := h.1.nonneg
  have hΔ : 0 ≤ Δ := h.2.nonneg
  refine ⟨(h.1.smul a).mono_C (mul_le_mul_of_nonneg_right ha hα), ?_⟩
  have e1 : a' • f' - a • f = (a' - a) • f' + a • (f' - f) := by rw [sub_smul, smul_sub]; abel
  have b1 := (h.upper hr).smul (a' - a)
  have b2 := h.2.smul a
  rw [e1]
  refine ((b1.add hn b2)).mono_C ?_
  have : ‖a' - a‖ * (α + Δ) ≤ Δa * (α + Δ) := mul_le_mul_of_nonneg_right ha' (by linarith)
  have : ‖a‖ * Δ ≤ αa * Δ := mul_le_mul_of_nonneg_right ha hΔ
  nlinarith


theorem Bd.sum_range {v : Idx → ℝ} (hv : ∀ p, 0 ≤ v p) {c : ℕ → ℝ} {g : ℕ → S ρ} (h : ∀ i, Bd v (c i) (g i)) (n : ℕ) :
    Bd v (∑ i ∈ Finset.range n, c i) (∑ i ∈ Finset.range n, g i) := by
  induction n with
  | zero => simpa using Bd.zero (v := v) (le_refl (0 : ℝ))
  | succ n ih => rw [Finset.sum_range_succ, Finset.sum_range_succ]; exact ih.add hv (h n)

theorem bd_pow (hr : 0 < r) (hσ : 0 ≤ σ) {A : ℝ} {a : S ρ} (h : Bd (uW r σ) A a) (n : ℕ) : Bd (uW r σ) (A ^ n) (a ^ n) := by
  have hn := uW_nonneg hr.le σ
  have hm : ∀ p q, uW r σ (p + q) ≤ uW r σ p * uW r σ q := fun p q => uW_add hr.le hσ p q
  induction n with
  | zero => simpa using bd_one (ρ := ρ) (r := r) σ
  | succ n ih => rw [pow_succ, pow_succ]; exact Bd.mul1 hn hn hm ih h

/-- **`exp a − 1`** in a weight: `‖exp a − 1‖ ≤ exp A − 1`. -/
theorem bd_exp_sub_one (hr : 0 < r) (hσ : 0 ≤ σ) {A : ℝ} {a : S ρ} (h : Bd (uW r σ) A a) :
    Bd (uW r σ) (Real.exp A - 1) (NormedSpace.exp a - 1) := by
  have hn := uW_nonneg hr.le σ
  have hA : 0 ≤ A := h.nonneg
  have hs : HasSum (fun n : ℕ => ((n.factorial : ℂ)⁻¹) • a ^ n) (NormedSpace.exp a) := by
    have := NormedSpace.expSeries_hasSum_exp (𝕂 := ℂ) a
    simpa [NormedSpace.expSeries_apply_eq] using this
  have ht := (hs.tendsto_sum_nat.comp (tendsto_add_atTop_nat 1)).sub_const (1 : S ρ)
  refine Bd.of_tendsto (l := atTop) ht (Eventually.of_forall fun N => ?_)
  have h1 : (∑ i ∈ Finset.range (N + 1), ((i.factorial : ℂ)⁻¹) • a ^ i) - 1 =
      ∑ i ∈ Finset.range N, ((((i + 1).factorial : ℂ)⁻¹) • a ^ (i + 1)) := by
    rw [Finset.sum_range_succ']; simp
  simp only [Function.comp_apply]
  rw [h1]
  have h2 := Bd.sum_range hn (c := fun i => A ^ (i + 1) / ((i + 1).factorial : ℝ)) (g := fun i => ((((i + 1).factorial : ℂ)⁻¹) • a ^ (i + 1)))
    (fun i => by
      have := (bd_pow hr hσ h (i + 1)).smul (((i + 1).factorial : ℂ)⁻¹)
      refine this.mono_C (le_of_eq ?_)
      rw [norm_inv, Complex.norm_natCast]; ring) N
  refine h2.mono_C ?_
  have h3 := Real.sum_le_exp_of_nonneg hA (N + 1)
  rw [Finset.sum_range_succ'] at h3
  simp only [pow_zero, Nat.factorial_zero, Nat.cast_one, div_one] at h3
  linarith

end Pair

end DSS.NKHypGrow
