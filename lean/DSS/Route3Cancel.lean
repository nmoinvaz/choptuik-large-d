import Mathlib

/-!
# P6 route 3: the O(1/j) cancellations (notes/P6_route3.md §1–2; FORMAL.md row 19; #1135)

The one-step model of P6_route3.md §1 is order 3 of amp_flint's recursion for a target harmonic ν, with order-1 Kummer
inputs d̃_l = d₀ T^λ_l, T^λ_l = (α_λ)_l (β_λ)_l / l!, α_λ = (1 + iλω)/2, β_λ = (2 + iλω)/2. Its increment is
ΔR_j/K_ν = Σ_λ C_λ(j) ρ^λ_j + O(j⁻³), ρ^λ_j = T^λ_j/T^ν_j, and `solver/proof/route3_cancel.py`'s `tail()` writes
C_λ from the near-end terms (i = 1, 2 of both convolutions), the far-end terms (i = j + 1), the de-mixing and the ψ
normalisation. `Inputs.C` is `tail()`'s C_λ term for term. Its ratios T^λ_{j−k}/T^ν_{j+1} (without ρ^λ_j) are
1/(a^ν_j ∏_{q=1}^{k} a^λ_{j−q}), one formula for λ = ν and λ ≠ ν, as in `tail()`'s two branches.

What is proved, for real j → ∞:

1. `Inputs.tendsto_jC`: for any finite inputs (labels λ_r, initial values d₀^r, degrees, a filter on the total
   degree), any target ν, any ω ≠ 0 and any family λ, j C_λ(j) → Σ_{λ_r = λ} (κ_r − 1) F²_{ν−λ_r} d₀^r, where κ_r is
   the factor on the ψ term (λ_r = ν) or on the de-mixing (λ_r ≠ ν), 1 in the model;
2. `Inputs.cancel`: in the model the O(1/j) coefficient of every family vanishes, j C_λ(j) → 0 (so C_λ has no j¹,
   j⁰ or j⁻¹ term); `Inputs.cancel_nat` along the integers;
3. `cancel_h1`, `cancel_h3`, `cancel_nu`: the script's three cases, the last for every real ν, every ω ≠ 0 and all
   amplitudes b₊, b₋, p₋, p₀, p₊;
4. `h1_demix`, `h1_psi`, `h3_demix`: with E or h₂ times 3/2 (the script's mutations) the coefficients are −i/8, −i/4
   and i/8, the values in P6_route3.md §2;
5. `h1_symF`, `h1_symG`: at h1 the model's families +1 and −1 equal F and G of `exact_sigma._sym_tail`, the h1 tail
   written out by hand for target 1, as exact identities in j and ω. So `Inputs.C` (admissible triples, F², the
   de-mixing and ψ terms) reproduces that separate derivation; the two share the transcription of the recursion's
   terms, not the bookkeeping.

The proof is the mechanism that §2 reads off the symbolic result. The two near-end i = 1 terms of a triple (p, q, r)
give −d₀^p d₀^q d₀^r/4 (`lim_near`), the i = 2 and far-end terms are O(j⁻²) (`lim_near`, `lim_far`), and the de-mixing
or ψ term of input r gives κ_r F²_{ν−λ_r} d₀^r (`lim_single`), where F²_{ν−λ_r} d₀^r is the sum of d₀^p d₀^q d₀^r/4
over the same triples (`sum_near_eq`). So the cancellation holds input by input, for any inputs.

Not proved here: that the remainder after `tail()`'s families is O(j⁻³) (the script checks it numerically with
`--numeric`, and against `_sym_tail` on h1), and the j⁻² remainder (§3, §9–11). The exact split
ΔR_j/K_ν = Σ_λ C_λ ρ^λ_j + r_j, with r_j the interior terms, is `Route3Split.split_family`.

`demix_control` and `psi_control` are mutated statements proved false; every other theorem has a MustFail break.
-/

namespace DSS.Route3Cancel

open Complex Filter Topology Finset

noncomputable section

/-- 1/j → 0 in ℂ. -/
theorem tendsto_inv_ofReal : Tendsto (fun j : ℝ => ((j : ℂ))⁻¹) atTop (𝓝 0) := by
  have := (Complex.continuous_ofReal.tendsto 0).comp tendsto_inv_atTop_zero
  simpa [Function.comp_def] using this

/-- (j + a)/(j + b) → 1. -/
theorem lin_ratio (a b : ℂ) : Tendsto (fun j : ℝ => ((j : ℂ) + a) / ((j : ℂ) + b)) atTop (𝓝 1) := by
  have h := ((tendsto_const_nhds (x := (1 : ℂ))).add (tendsto_inv_ofReal.const_mul a)).div
    ((tendsto_const_nhds (x := (1 : ℂ))).add (tendsto_inv_ofReal.const_mul b)) (by simp)
  simp only [mul_zero, add_zero, div_one] at h
  refine h.congr' ?_
  filter_upwards [eventually_gt_atTop 0] with j hj
  have hj' : (j : ℂ) ≠ 0 := by exact_mod_cast hj.ne'
  simp only [Pi.div_apply]
  rw [show (1 : ℂ) + a * (j : ℂ)⁻¹ = ((j : ℂ) + a) / j by field_simp,
    show (1 : ℂ) + b * (j : ℂ)⁻¹ = ((j : ℂ) + b) / j by field_simp, div_div_div_cancel_right₀ hj']

/-- 1/(j + a) → 0. -/
theorem lin_inv (a : ℂ) : Tendsto (fun j : ℝ => ((j : ℂ) + a)⁻¹) atTop (𝓝 0) := by
  have h := tendsto_inv_ofReal.mul (lin_ratio 0 a)
  rw [zero_mul] at h
  refine h.congr' ?_
  filter_upwards [eventually_gt_atTop 0] with j hj
  have hj' : (j : ℂ) ≠ 0 := by exact_mod_cast hj.ne'
  rw [add_zero, ← mul_div_assoc, inv_mul_cancel₀ hj', one_div]

/-- j + a ≠ 0 when its real part is positive. -/
theorem lin_ne {j : ℝ} {a : ℂ} (h : 0 < j + a.re) : (j : ℂ) + a ≠ 0 := by
  intro e
  have := congrArg Complex.re e
  simp at this
  linarith

/-- α_λ = (1 + iλω)/2. -/
def al (w lam : ℝ) : ℂ := (1 + I * lam * w) / 2

/-- β_λ = (2 + iλω)/2. -/
def be (w lam : ℝ) : ℂ := (2 + I * lam * w) / 2

/-- Re α_λ = 1/2. -/
@[simp] theorem re_al (w lam : ℝ) : (al w lam).re = 1 / 2 := by simp [al]

/-- Re β_λ = 1. -/
@[simp] theorem re_be (w lam : ℝ) : (be w lam).re = 1 := by simp [be]

/-- a^λ_l = (l + α_λ)(l + β_λ)/(l + 1), the step T^λ_{l+1}/T^λ_l. -/
def A (w lam : ℝ) (l : ℂ) : ℂ := (l + al w lam) * (l + be w lam) / (l + 1)

/-- c_j = (2j + 2 + iνω)/(4(j + 1)). -/
def cj (w nu : ℝ) (J : ℂ) : ℂ := (2 * J + 2 + I * nu * w) / (4 * (J + 1))

/-- T^ν_j/T^ν_{j+1} = 1/a^ν_j. -/
def r0 (w nu : ℝ) (J : ℂ) : ℂ := (A w nu J)⁻¹

/-- T^λ_{j-1}/T^ν_{j+1} without ρ^λ_j. -/
def r1 (w nu lam : ℝ) (J : ℂ) : ℂ := (A w nu J * A w lam (J - 1))⁻¹

/-- T^λ_{j-2}/T^ν_{j+1} without ρ^λ_j. -/
def r2 (w nu lam : ℝ) (J : ℂ) : ℂ := (A w nu J * A w lam (J - 1) * A w lam (J - 2))⁻¹

/-- a^λ_{j−1} with its factors written as j + const. -/
theorem A_sub1 (w lam : ℝ) (J : ℂ) : A w lam (J - 1) = (J + (al w lam - 1)) * (J + (be w lam - 1)) / J := by
  simp only [A]; ring

/-- a^λ_{j−2} with its factors written as j + const. -/
theorem A_sub2 (w lam : ℝ) (J : ℂ) :
    A w lam (J - 2) = (J + (al w lam - 2)) * (J + (be w lam - 2)) / (J + -1) := by
  simp only [A]; ring

/-- j T^ν_j/T^ν_{j+1} → 1. -/
theorem lim_r0 (w nu : ℝ) : Tendsto (fun j : ℝ => (j : ℂ) * r0 w nu j) atTop (𝓝 1) := by
  have h := (lin_ratio 0 (al w nu)).mul (lin_ratio 1 (be w nu))
  simp only [mul_one, add_zero] at h
  refine h.congr' ?_
  filter_upwards [eventually_gt_atTop 2] with j hj
  have e1 := lin_ne (j := j) (a := al w nu) (by simp; linarith)
  have e2 := lin_ne (j := j) (a := be w nu) (by simp; linarith)
  have e3 := lin_ne (j := j) (a := 1) (by simp; linarith)
  simp only [r0, A]
  field_simp

/-- Every linear factor of the model is non-zero for j > 2. -/
theorem facts (w nu lam : ℝ) {j : ℝ} (hj : 2 < j) :
    (j : ℂ) ≠ 0 ∧ (j : ℂ) + 1 ≠ 0 ∧ (j : ℂ) + -1 ≠ 0 ∧ (j : ℂ) + al w nu ≠ 0 ∧ (j : ℂ) + be w nu ≠ 0 ∧
      (j : ℂ) + (al w lam - 1) ≠ 0 ∧ (j : ℂ) + (be w lam - 1) ≠ 0 ∧
      (j : ℂ) + (al w lam - 2) ≠ 0 ∧ (j : ℂ) + (be w lam - 2) ≠ 0 := by
  refine ⟨?_, lin_ne ?_, lin_ne ?_, lin_ne ?_, lin_ne ?_, lin_ne ?_, lin_ne ?_, lin_ne ?_, lin_ne ?_⟩
  · exact_mod_cast (by linarith : (0 : ℝ) < j).ne'
  all_goals simp; linarith

/-- c_j → 1/2. -/
theorem lim_cj (w nu : ℝ) : Tendsto (fun j : ℝ => cj w nu j) atTop (𝓝 (1 / 2)) := by
  have h := (lin_ratio ((2 + I * nu * w) / 2) 1).const_mul (1 / 2 : ℂ)
  rw [mul_one] at h
  refine h.congr' ?_
  filter_upwards [eventually_gt_atTop 2] with j hj
  obtain ⟨-, e1, -⟩ := facts w nu nu hj
  simp only [cj]
  field_simp
  ring

/-- j c_j (2j - 1 + s) T^λ_{j-1}/T^ν_{j+1} → 1. -/
theorem lim_near1 (w nu lam : ℝ) (s : ℂ) :
    Tendsto (fun j : ℝ => (j : ℂ) * (cj w nu j * (2 * j - 1 + s) * r1 w nu lam j)) atTop (𝓝 1) := by
  have h := ((((lim_cj w nu).const_mul 2).mul (lin_ratio ((s - 1) / 2) (al w nu))).mul
    (lin_ratio 1 (be w nu))).mul ((lin_ratio 0 (al w lam - 1)).mul (lin_ratio 0 (be w lam - 1)))
  simp only [mul_one, add_zero] at h
  norm_num at h
  refine h.congr' ?_
  filter_upwards [eventually_gt_atTop 2] with j hj
  obtain ⟨e0, e1, -, e3, e4, e5, e6, -, -⟩ := facts w nu lam hj
  simp only [r1, A_sub1]
  simp only [A]
  field_simp
  ring

/-- j T^λ_{j-1}/T^ν_{j+1} → 0. -/
theorem lim_r1 (w nu lam : ℝ) : Tendsto (fun j : ℝ => (j : ℂ) * r1 w nu lam j) atTop (𝓝 0) := by
  have h := (((lin_ratio 0 (al w nu)).mul (lin_ratio 1 (be w nu))).mul (lin_ratio 0 (al w lam - 1))).mul
    (lin_inv (be w lam - 1))
  simp only [mul_one, mul_zero, add_zero] at h
  refine h.congr' ?_
  filter_upwards [eventually_gt_atTop 2] with j hj
  obtain ⟨e0, e1, -, e3, e4, e5, e6, -, -⟩ := facts w nu lam hj
  simp only [r1, A_sub1]
  simp only [A]
  field_simp

/-- j c_j (2j - 3 + s) T^λ_{j-2}/T^ν_{j+1} → 0. -/
theorem lim_near2 (w nu lam : ℝ) (s : ℂ) :
    Tendsto (fun j : ℝ => (j : ℂ) * (cj w nu j * (2 * j - 3 + s) * r2 w nu lam j)) atTop (𝓝 0) := by
  have h := ((((((lim_cj w nu).const_mul 2).mul (lin_ratio ((s - 3) / 2) (al w nu))).mul
    (lin_ratio 1 (be w nu))).mul ((lin_ratio 0 (al w lam - 1)).mul (lin_ratio 0 (be w lam - 1)))).mul
    (lin_ratio (-1) (al w lam - 2))).mul (lin_inv (be w lam - 2))
  simp only [mul_one, mul_zero, add_zero] at h
  refine h.congr' ?_
  filter_upwards [eventually_gt_atTop 2] with j hj
  obtain ⟨e0, e1, e2, e3, e4, e5, e6, e7, e8⟩ := facts w nu lam hj
  simp only [r2, A_sub1, A_sub2]
  simp only [A]
  field_simp
  ring

/-- j (1/(j + α_ν) + 1/(j + β_ν)) → 2. -/
theorem lim_psi (w nu : ℝ) :
    Tendsto (fun j : ℝ => (j : ℂ) * (((j : ℂ) + al w nu)⁻¹ + ((j : ℂ) + be w nu)⁻¹)) atTop (𝓝 2) := by
  have h := (lin_ratio 0 (al w nu)).add (lin_ratio 0 (be w nu))
  norm_num at h
  refine h.congr fun j => ?_
  ring

/-- j (a^λ_j/a^ν_j - 1) → iω(λ - ν). -/
theorem lim_demix (w nu lam : ℝ) :
    Tendsto (fun j : ℝ => (j : ℂ) * (A w lam j / A w nu j - 1)) atTop (𝓝 (I * (lam - nu) * w)) := by
  have h := (((lin_ratio 0 (al w nu)).mul (lin_ratio 0 (be w nu))).const_mul (I * (lam - nu) * w)).add
    (((lin_ratio 0 (al w nu)).mul (lin_inv (be w nu))).const_mul
      (al w lam * be w lam - al w nu * be w nu))
  simp only [mul_one, mul_zero, add_zero] at h
  refine h.congr' ?_
  filter_upwards [eventually_gt_atTop 2] with j hj
  obtain ⟨e0, e1, -, e3, e4, -⟩ := facts w nu lam hj
  obtain ⟨-, -, -, e3', e4', -⟩ := facts w lam lam hj
  simp only [A]
  field_simp
  simp only [al, be]
  ring

/-- T^λ_1 = α_λ β_λ. -/
def T1 (w lam : ℝ) : ℂ := al w lam * be w lam

/-- The near-end terms (i = 1, 2 of both convolutions) that the triple (p, q, r) adds to family λ_r. -/
def near (w nu lp lq lr : ℝ) (dp dq dr J : ℂ) : ℂ :=
  -(cj w nu J * (dp * dq / 8) * (2 * J - 1 + I * lr * w) * dr * r1 w nu lr J)
    - dp * dq / 8 * dr * r0 w nu J
    - cj w nu J * (dp * dq * (T1 w lq + T1 w lp) / 16) * (2 * J - 3 + I * lr * w) * dr * r2 w nu lr J
    - dp * dq * (T1 w lq + T1 w lp) / 16 * dr * r1 w nu lr J

/-- The far-end term (i = j + 1, at l = 0 or l = j) that the triple adds to family λ_q or λ_p. -/
def far (w nu : ℝ) (dp dq dr J : ℂ) : ℂ := -(dr * dp * dq) / (8 * (J + 1)) * r0 w nu J

/-- The ψ normalisation (h = ν - λ_r = 0) or the de-mixing term (h ≠ 0) of input r, with the mutation
factors κ_ψ, κ_E (1 in the model). -/
def single (w nu lr : ℝ) (kE kP F2 dr J : ℂ) : ℂ :=
  if nu - lr = 0 then kP * (F2 / 2) * dr * ((J + al w nu)⁻¹ + (J + be w nu)⁻¹)
  else -F2 / (I * (nu - lr) * w) * kE * dr * (A w lr J / A w nu J - 1)

/-- j × (the near-end terms of a triple) → −d₀^p d₀^q d₀^r/4: the two i = 1 terms give −d₀^p d₀^q d₀^r/8 each,
the two i = 2 terms 0. -/
theorem lim_near (w nu lp lq lr : ℝ) (dp dq dr : ℂ) :
    Tendsto (fun j : ℝ => (j : ℂ) * near w nu lp lq lr dp dq dr j) atTop (𝓝 (-(dp * dq * dr) / 4)) := by
  have h := ((((lim_near1 w nu lr (I * lr * w)).const_mul (-(dp * dq / 8 * dr))).sub
    ((lim_r0 w nu).const_mul (dp * dq / 8 * dr))).sub
    ((lim_near2 w nu lr (I * lr * w)).const_mul (dp * dq * (T1 w lq + T1 w lp) / 16 * dr))).sub
    ((lim_r1 w nu lr).const_mul (dp * dq * (T1 w lq + T1 w lp) / 16 * dr))
  rw [show -(dp * dq / 8 * dr) * 1 - dp * dq / 8 * dr * 1 - dp * dq * (T1 w lq + T1 w lp) / 16 * dr * 0 -
    dp * dq * (T1 w lq + T1 w lp) / 16 * dr * 0 = -(dp * dq * dr) / 4 by ring] at h
  refine h.congr fun j => ?_
  simp only [near]
  ring

/-- j × (a far-end term) → 0. -/
theorem lim_far (w nu : ℝ) (dp dq dr : ℂ) :
    Tendsto (fun j : ℝ => (j : ℂ) * far w nu dp dq dr j) atTop (𝓝 0) := by
  have h := ((lin_inv 1).mul (lim_r0 w nu)).const_mul (-(dr * dp * dq) / 8)
  simp only [zero_mul, mul_zero] at h
  refine h.congr' ?_
  filter_upwards [eventually_gt_atTop 2] with j hj
  obtain ⟨-, e1, -⟩ := facts w nu nu hj
  simp only [far]
  field_simp

/-- j × (the ψ or de-mixing term of input r) → κ_r F² d₀^r. -/
theorem lim_single (w nu lr : ℝ) (hw : w ≠ 0) (kE kP F2 dr : ℂ) :
    Tendsto (fun j : ℝ => (j : ℂ) * single w nu lr kE kP F2 dr j) atTop
      (𝓝 ((if nu - lr = 0 then kP else kE) * F2 * dr)) := by
  unfold single
  split_ifs with h0
  · have h := (lim_psi w nu).const_mul (kP * (F2 / 2) * dr)
    rw [show kP * (F2 / 2) * dr * 2 = kP * F2 * dr by ring] at h
    refine h.congr fun j => ?_
    ring
  · have h := (lim_demix w nu lr).const_mul (-F2 / (I * (nu - lr) * w) * kE * dr)
    have hh : ((nu - lr : ℝ) : ℂ) ≠ 0 := by exact_mod_cast h0
    have hw' : (w : ℂ) ≠ 0 := by exact_mod_cast hw
    push_cast at hh
    rw [show -F2 / (I * (nu - lr) * w) * kE * dr * (I * (lr - nu) * w) = kE * F2 * dr by
      field_simp; ring] at h
    refine h.congr fun j => ?_
    ring

/-- The order-1 inputs: labels λ, initial values d₀ and degrees, with the filter on the total degree of a product
(`fun _ => true` keeps every product; `fun n => decide (n = 1)` keeps those linear in the perturbations). -/
structure Inputs (ι : Type*) where
  lam : ι → ℝ
  d : ι → ℂ
  g : ι → ℕ
  ok : ℕ → Bool

namespace Inputs

variable {ι : Type*} [Fintype ι] (M : Inputs ι) (w nu : ℝ)

/-- The triples of the order-3 forcing: kept degree, labels adding up to the target ν. -/
abbrev adm (p q r : ι) : Prop := M.ok (M.g p + M.g q + M.g r) = true ∧ M.lam p + M.lam q + M.lam r = nu

/-- F²_h at h = ν - λ_r, over the pairs whose degree with r is kept: Σ_{λ_p + λ_q = h} F_p F_q, F = d₀/2. -/
def F2 (r : ι) : ℂ :=
  ∑ p, ∑ q, if M.ok (M.g p + M.g q + M.g r) = true ∧ M.lam p + M.lam q = nu - M.lam r then M.d p * M.d q / 4
    else 0

/-- C_λ(j), the coefficient of ρ^λ_j in ΔR_j/K_ν (route3_cancel.py's tail()), with the mutation factors κ_E, κ_ψ. -/
def C (kE kP : ℂ) (fam : ℝ) (J : ℂ) : ℂ :=
  (∑ p, ∑ q, ∑ r, if M.adm nu p q r then
      (if M.lam r = fam then near w nu (M.lam p) (M.lam q) (M.lam r) (M.d p) (M.d q) (M.d r) J else 0)
        + (if M.lam q = fam then far w nu (M.d p) (M.d q) (M.d r) J else 0)
        + (if M.lam p = fam then far w nu (M.d p) (M.d q) (M.d r) J else 0)
    else 0)
  + ∑ r, if M.lam r = fam then single w nu (M.lam r) kE kP (M.F2 nu r) (M.d r) J else 0

/-- Σ_p Σ_q Σ_r = Σ_r Σ_p Σ_q. -/
theorem sum3_comm (f : ι → ι → ι → ℂ) : ∑ p, ∑ q, ∑ r, f p q r = ∑ r, ∑ p, ∑ q, f p q r :=
  calc ∑ p, ∑ q, ∑ r, f p q r = ∑ p, ∑ r, ∑ q, f p q r := Finset.sum_congr rfl fun _ _ => Finset.sum_comm
    _ = ∑ r, ∑ p, ∑ q, f p q r := Finset.sum_comm

/-- The near-end limits of the triples (·, ·, r) add up to -F²_{ν-λ_r} d₀^r. -/
theorem sum_near_eq (fam : ℝ) (r : ι) :
    (∑ p, ∑ q, if M.adm nu p q r then (if M.lam r = fam then -(M.d p * M.d q * M.d r) / 4 else 0) else 0) =
      if M.lam r = fam then -(M.F2 nu r * M.d r) else 0 := by
  split_ifs with hr
  · simp only [F2, Finset.sum_mul, ← Finset.sum_neg_distrib]
    refine Finset.sum_congr rfl fun p _ => Finset.sum_congr rfl fun q _ => ?_
    have e : M.adm nu p q r ↔ (M.ok (M.g p + M.g q + M.g r) = true ∧ M.lam p + M.lam q = nu - M.lam r) := by
      constructor <;> rintro ⟨h1, h2⟩ <;> exact ⟨h1, by linarith⟩
    split_ifs <;> first | ring1 | (exfalso; tauto)
  · simp

/-- A limit under a condition that does not depend on j. -/
theorem tendsto_ite {c : Prop} [Decidable c] {f : ℝ → ℂ} {L : ℂ} (h : Tendsto f atTop (𝓝 L)) :
    Tendsto (fun j => if c then f j else 0) atTop (𝓝 (if c then L else 0)) := by
  split_ifs
  · exact h
  · exact tendsto_const_nhds

/-- lim j C_λ(j) = Σ_{λ_r = λ} (κ_r - 1) F²_{ν-λ_r} d₀^r, with κ_r = κ_ψ if λ_r = ν and κ_E otherwise. -/
theorem tendsto_jC (hw : w ≠ 0) (kE kP : ℂ) (fam : ℝ) :
    Tendsto (fun j : ℝ => (j : ℂ) * M.C w nu kE kP fam j) atTop
      (𝓝 (∑ r, if M.lam r = fam then
        ((if nu - M.lam r = 0 then kP else kE) - 1) * M.F2 nu r * M.d r else 0)) := by
  have h := (tendsto_finsetSum (univ : Finset ι) fun p _ => tendsto_finsetSum (univ : Finset ι) fun q _ =>
    tendsto_finsetSum (univ : Finset ι) fun r _ => tendsto_ite (c := M.adm nu p q r)
      (((tendsto_ite (c := M.lam r = fam) (lim_near w nu (M.lam p) (M.lam q) (M.lam r) (M.d p) (M.d q)
        (M.d r))).add (tendsto_ite (c := M.lam q = fam) (lim_far w nu (M.d p) (M.d q) (M.d r)))).add
        (tendsto_ite (c := M.lam p = fam) (lim_far w nu (M.d p) (M.d q) (M.d r))))).add
    (tendsto_finsetSum (univ : Finset ι) fun r _ => tendsto_ite (c := M.lam r = fam)
      (lim_single w nu (M.lam r) hw kE kP (M.F2 nu r) (M.d r)))
  convert h using 1
  · funext j
    simp only [C, mul_add, Finset.mul_sum, mul_ite, mul_zero]
  · congr 1
    simp only [ite_self, add_zero]
    rw [sum3_comm, ← Finset.sum_add_distrib]
    apply Finset.sum_congr rfl
    intro r _
    rw [M.sum_near_eq nu fam r]
    split_ifs <;> ring

/-- **The O(1/j) cancellation.** In the model (κ = 1) j C_λ(j) → 0 for every family λ. -/
theorem cancel (hw : w ≠ 0) (fam : ℝ) :
    Tendsto (fun j : ℝ => (j : ℂ) * M.C w nu 1 1 fam j) atTop (𝓝 0) := by
  simpa using M.tendsto_jC w nu hw 1 1 fam

/-- The same along the integers j. -/
theorem cancel_nat (hw : w ≠ 0) (fam : ℝ) :
    Tendsto (fun j : ℕ => (j : ℂ) * M.C w nu 1 1 fam j) atTop (𝓝 0) := by
  simpa [Function.comp_def] using (M.cancel w nu hw fam).comp tendsto_natCast_atTop_atTop

end Inputs

/-- The background inputs of h1 and h3: labels +1, −1 with d₀ = −i, +i, every product kept. -/
def bg : Inputs (Fin 2) := ⟨![1, -1], ![-I, I], ![0, 0], fun _ => true⟩

/-- The ν case: background +1, −1 (b₊, b₋, degree 0) and perturbations ν − 2, ν, ν + 2 (p₋, p₀, p₊, degree 1),
keeping the products linear in the perturbations. -/
def nuIn (nu : ℝ) (bp bm pm p0 pp : ℂ) : Inputs (Fin 5) :=
  ⟨![1, -1, nu - 2, nu, nu + 2], ![bp, bm, pm, p0, pp], ![0, 0, 1, 1, 1], fun n => decide (n = 1)⟩

/-- Case h1: target 1. -/
theorem cancel_h1 (w : ℝ) (hw : w ≠ 0) (fam : ℝ) :
    Tendsto (fun j : ℝ => (j : ℂ) * bg.C w 1 1 1 fam j) atTop (𝓝 0) :=
  bg.cancel w 1 hw fam

/-- Case h3: target 3, the first tuned order of harmonic 3. -/
theorem cancel_h3 (w : ℝ) (hw : w ≠ 0) (fam : ℝ) :
    Tendsto (fun j : ℝ => (j : ℂ) * bg.C w 3 1 1 fam j) atTop (𝓝 0) :=
  bg.cancel w 3 hw fam

/-- Case ν: identically in ν, ω ≠ 0 and the amplitudes. -/
theorem cancel_nu (nu w : ℝ) (hw : w ≠ 0) (bp bm pm p0 pp : ℂ) (fam : ℝ) :
    Tendsto (fun j : ℝ => (j : ℂ) * (nuIn nu bp bm pm p0 pp).C w nu 1 1 fam j) atTop (𝓝 0) :=
  (nuIn nu bp bm pm p0 pp).cancel w nu hw fam

/-- h1 with E × 3/2: family −1 has j C → −i/8 (P6_route3.md §2). -/
theorem h1_demix (w : ℝ) (hw : w ≠ 0) :
    Tendsto (fun j : ℝ => (j : ℂ) * bg.C w 1 (3 / 2) 1 (-1) j) atTop (𝓝 (-I / 8)) := by
  convert bg.tendsto_jC w 1 hw (3 / 2) 1 (-1) using 2
  simp [Inputs.F2, bg, Fin.sum_univ_two]
  norm_num
  ring

/-- h1 with h₂ × 3/2: family +1 has j C → −i/4 (P6_route3.md §2). -/
theorem h1_psi (w : ℝ) (hw : w ≠ 0) :
    Tendsto (fun j : ℝ => (j : ℂ) * bg.C w 1 1 (3 / 2) 1 j) atTop (𝓝 (-I / 4)) := by
  convert bg.tendsto_jC w 1 hw 1 (3 / 2) 1 using 2
  simp [Inputs.F2, bg, Fin.sum_univ_two]
  norm_num
  ring

/-- h3 with E × 3/2: family +1 has j C → i/8 (P6_route3.md §2). -/
theorem h3_demix (w : ℝ) (hw : w ≠ 0) :
    Tendsto (fun j : ℝ => (j : ℂ) * bg.C w 3 (3 / 2) 1 1 j) atTop (𝓝 (I / 8)) := by
  convert bg.tendsto_jC w 3 hw (3 / 2) 1 1 using 2
  simp [Inputs.F2, bg, Fin.sum_univ_two]
  norm_num
  ring

/-- Control of `cancel_h1`: with E × 3/2 (route3_cancel.py --mutate=demix) the O(1/j) part of family −1 does not
cancel. -/
theorem demix_control : ¬ ∀ w : ℝ, w ≠ 0 →
    Tendsto (fun j : ℝ => (j : ℂ) * bg.C w 1 (3 / 2) 1 (-1) j) atTop (𝓝 0) := by
  intro h
  have e := tendsto_nhds_unique (h 1 one_ne_zero) (h1_demix 1 one_ne_zero)
  norm_num [Complex.ext_iff] at e

/-- Control of `cancel_h1`: with h₂ × 3/2 (route3_cancel.py --mutate=psi) the O(1/j) part of family +1 does not
cancel. -/
theorem psi_control : ¬ ∀ w : ℝ, w ≠ 0 →
    Tendsto (fun j : ℝ => (j : ℂ) * bg.C w 1 1 (3 / 2) 1 j) atTop (𝓝 0) := by
  intro h
  have e := tendsto_nhds_unique (h 1 one_ne_zero) (h1_psi 1 one_ne_zero)
  norm_num [Complex.ext_iff] at e

/-- `exact_sigma._sym_tail`'s F(j), transcribed from its code: the h1 tail without ρ_j, derived there by hand for
target 1. -/
def symF (w : ℝ) (J : ℂ) : ℂ :=
  -((2 * J + 2 + I * w) / (4 * (J + 1)) * (1 / 8 * (-I * I + I * -I)) * (2 * J - 1 + I * w) * -I) *
      (A w 1 J * A w 1 (J - 1))⁻¹
    + -(1 / 8 * (-I * I + I * -I) * -I) * (A w 1 J)⁻¹
    + -((2 * J + 2 + I * w) / (4 * (J + 1)) *
        (1 / 16 * (-I * I * (A w (-1) 0 + A w 1 0) + I * -I * (A w 1 0 + A w (-1) 0))) * (2 * J - 3 + I * w) * -I) *
      (A w 1 J * A w 1 (J - 1) * A w 1 (J - 2))⁻¹
    + -(1 / 16 * (-I * I * (A w (-1) 0 + A w 1 0) + I * -I * (A w 1 0 + A w (-1) 0)) * -I) *
      (A w 1 J * A w 1 (J - 1))⁻¹
    + -(-I * -I * I) / (8 * (J + 1)) * (A w 1 J)⁻¹
    + -(-I * I * -I) / (8 * (J + 1)) * (A w 1 J)⁻¹
    + -(I * -I * -I) / (8 * (J + 1)) * (A w 1 J)⁻¹
    + -(I * -I * -I) / (8 * (J + 1)) * (A w 1 J)⁻¹
    + 1 / 4 * -I * (1 / (J + (1 + I * w) / 2) + 1 / (J + (2 + I * w) / 2))

/-- At h1 the model's family +1 is `_sym_tail`'s F, identically in j and ω. -/
theorem h1_symF (w : ℝ) (J : ℂ) : bg.C w 1 1 1 1 J = symF w J := by
  have hT : ∀ l, A w l 0 = T1 w l := fun l => by simp [A, T1]
  simp [Inputs.C, Inputs.F2, Inputs.adm, bg, Fin.sum_univ_two, near, far, single, symF, r0, r1, r2, hT, al, be,
    cj]
  norm_num
  ring

/-- `exact_sigma._sym_tail`'s G(j), the coefficient of ρ_j, transcribed from its code. -/
def symG (w : ℝ) (J : ℂ) : ℂ :=
  -((2 * J + 2 + I * w) / (4 * (J + 1)) * (1 / 8 * (-I * -I)) * (2 * J - 1 + -I * w) * I) *
      (A w 1 J * A w (-1) (J - 1))⁻¹
    + -(1 / 8 * (-I * -I) * I) * (A w 1 J)⁻¹
    + -((2 * J + 2 + I * w) / (4 * (J + 1)) * (1 / 16 * (-I * -I * (A w 1 0 + A w 1 0))) * (2 * J - 3 + -I * w) *
        I) * (A w 1 J * A w (-1) (J - 1) * A w (-1) (J - 2))⁻¹
    + -(1 / 16 * (-I * -I * (A w 1 0 + A w 1 0)) * I) * (A w 1 J * A w (-1) (J - 1))⁻¹
    + -(-I * -I * I) / (8 * (J + 1)) * (A w 1 J)⁻¹
    + -(-I * I * -I) / (8 * (J + 1)) * (A w 1 J)⁻¹
    + 1 / (8 * I * w) * I * (A w (-1) J / A w 1 J - 1)

/-- At h1 the model's family −1 is `_sym_tail`'s G, identically in j and ω. -/
theorem h1_symG (w : ℝ) (J : ℂ) : bg.C w 1 1 1 (-1) J = symG w J := by
  have hT : ∀ l, A w l 0 = T1 w l := fun l => by simp [A, T1]
  simp [Inputs.C, Inputs.F2, Inputs.adm, bg, Fin.sum_univ_two, near, far, single, symG, r0, r1, r2, hT, al, be,
    cj]
  norm_num
  ring_nf
  simp only [Complex.inv_I]
  ring

end

end DSS.Route3Cancel
