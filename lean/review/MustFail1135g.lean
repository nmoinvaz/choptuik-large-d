import DSS

/-!
#1135: 33 mutated statements under the proof scripts of the true ones in `DSS/Route3Cancel.lean` (row 19 of
proof/FORMAL.md, P6 route 3's O(1/j) cancellations; the controls are not copied). This file must NOT compile. From
`lean/`:

    lake env lean review/MustFail1135g.lean      -- exit 1, with 34 errors (a script can fail at several steps)

It shows that those proof scripts do not close a false goal. Each mutated statement is false at the point its
docstring names. Made by the scratch script `mkmustfail1135g.py`, which copies each true theorem and changes only its
statement.
-/

namespace DSS.Route3Cancel

open Complex Filter Topology Finset

noncomputable section

/-- 1/j → 1: false, 1/j → 0 and ℂ is Hausdorff. -/
theorem wrong_tendsto_inv_ofReal : Tendsto (fun j : ℝ => ((j : ℂ))⁻¹) atTop (𝓝 1) := by
  have := (Complex.continuous_ofReal.tendsto 0).comp tendsto_inv_atTop_zero
  simpa [Function.comp_def] using this

/-- (j + a)/(j + b) → 2: false at a = b = 0, where the ratio is 1 for j ≠ 0. -/
theorem wrong_lin_ratio (a b : ℂ) : Tendsto (fun j : ℝ => ((j : ℂ) + a) / ((j : ℂ) + b)) atTop (𝓝 2) := by
  have h := ((tendsto_const_nhds (x := (1 : ℂ))).add (tendsto_inv_ofReal.const_mul a)).div
    ((tendsto_const_nhds (x := (1 : ℂ))).add (tendsto_inv_ofReal.const_mul b)) (by simp)
  simp only [mul_zero, add_zero, div_one] at h
  refine h.congr' ?_
  filter_upwards [eventually_gt_atTop 0] with j hj
  have hj' : (j : ℂ) ≠ 0 := by exact_mod_cast hj.ne'
  simp only [Pi.div_apply]
  rw [show (1 : ℂ) + a * (j : ℂ)⁻¹ = ((j : ℂ) + a) / j by field_simp,
    show (1 : ℂ) + b * (j : ℂ)⁻¹ = ((j : ℂ) + b) / j by field_simp, div_div_div_cancel_right₀ hj']

/-- 1/(j + a) → 1: false at a = 0, where 1/j → 0. -/
theorem wrong_lin_inv (a : ℂ) : Tendsto (fun j : ℝ => ((j : ℂ) + a)⁻¹) atTop (𝓝 1) := by
  have h := tendsto_inv_ofReal.mul (lin_ratio 0 a)
  rw [zero_mul] at h
  refine h.congr' ?_
  filter_upwards [eventually_gt_atTop 0] with j hj
  have hj' : (j : ℂ) ≠ 0 := by exact_mod_cast hj.ne'
  rw [add_zero, ← mul_div_assoc, inv_mul_cancel₀ hj', one_div]

/-- j + a ≠ 0 when j − Re a > 0: false at j = 1, a = −1. -/
theorem wrong_lin_ne {j : ℝ} {a : ℂ} (h : 0 < j - a.re) : (j : ℂ) + a ≠ 0 := by
  intro e
  have := congrArg Complex.re e
  simp at this
  linarith

/-- Re α_λ = 1: false at every ω, λ, where Re α_λ = 1/2. -/
theorem wrong_re_al (w lam : ℝ) : (al w lam).re = 1 := by simp [al]

/-- Re β_λ = 2: false at every ω, λ, where Re β_λ = 1. -/
theorem wrong_re_be (w lam : ℝ) : (be w lam).re = 2 := by simp [be]

/-- a^λ_{j−1} over j + 1: false at ω = 0, J = 2, where a_1 = 3/2 and the right side is 1. -/
theorem wrong_A_sub1 (w lam : ℝ) (J : ℂ) : A w lam (J - 1) = (J + (al w lam - 1)) * (J + (be w lam - 1)) / (J + 1) := by
  simp only [A]; ring

/-- a^λ_{j−2} over j + 1: false at ω = 0, J = 3, where a_1 = 3/2 and the right side is 3/4. -/
theorem wrong_A_sub2 (w lam : ℝ) (J : ℂ) :
    A w lam (J - 2) = (J + (al w lam - 2)) * (J + (be w lam - 2)) / (J + 1) := by
  simp only [A]; ring

/-- j − 3 ≠ 0 for j > 2: false at j = 3. -/
theorem wrong_facts (w nu lam : ℝ) {j : ℝ} (hj : 2 < j) :
    (j : ℂ) ≠ 0 ∧ (j : ℂ) + 1 ≠ 0 ∧ (j : ℂ) + -3 ≠ 0 ∧ (j : ℂ) + al w nu ≠ 0 ∧ (j : ℂ) + be w nu ≠ 0 ∧
      (j : ℂ) + (al w lam - 1) ≠ 0 ∧ (j : ℂ) + (be w lam - 1) ≠ 0 ∧
      (j : ℂ) + (al w lam - 2) ≠ 0 ∧ (j : ℂ) + (be w lam - 2) ≠ 0 := by
  refine ⟨?_, lin_ne ?_, lin_ne ?_, lin_ne ?_, lin_ne ?_, lin_ne ?_, lin_ne ?_, lin_ne ?_, lin_ne ?_⟩
  · exact_mod_cast (by linarith : (0 : ℝ) < j).ne'
  all_goals simp; linarith

/-- j/a^ν_j → 2: false, the limit is 1. -/
theorem wrong_lim_r0 (w nu : ℝ) : Tendsto (fun j : ℝ => (j : ℂ) * r0 w nu j) atTop (𝓝 2) := by
  have h := (lin_ratio 0 (al w nu)).mul (lin_ratio 1 (be w nu))
  simp only [mul_one, add_zero] at h
  refine h.congr' ?_
  filter_upwards [eventually_gt_atTop 2] with j hj
  have e1 := lin_ne (j := j) (a := al w nu) (by simp; linarith)
  have e2 := lin_ne (j := j) (a := be w nu) (by simp; linarith)
  have e3 := lin_ne (j := j) (a := 1) (by simp; linarith)
  simp only [r0, A]
  field_simp

/-- c_j → 1: false, the limit is 1/2. -/
theorem wrong_lim_cj (w nu : ℝ) : Tendsto (fun j : ℝ => cj w nu j) atTop (𝓝 1) := by
  have h := (lin_ratio ((2 + I * nu * w) / 2) 1).const_mul (1 / 2 : ℂ)
  rw [mul_one] at h
  refine h.congr' ?_
  filter_upwards [eventually_gt_atTop 2] with j hj
  obtain ⟨-, e1, -⟩ := facts w nu nu hj
  simp only [cj]
  field_simp
  ring

/-- The i = 1 ratio times j → 2: false, the limit is 1. -/
theorem wrong_lim_near1 (w nu lam : ℝ) (s : ℂ) :
    Tendsto (fun j : ℝ => (j : ℂ) * (cj w nu j * (2 * j - 1 + s) * r1 w nu lam j)) atTop (𝓝 2) := by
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

/-- j T^λ_{j−1}/T^ν_{j+1} → 1: false, the limit is 0. -/
theorem wrong_lim_r1 (w nu lam : ℝ) : Tendsto (fun j : ℝ => (j : ℂ) * r1 w nu lam j) atTop (𝓝 1) := by
  have h := (((lin_ratio 0 (al w nu)).mul (lin_ratio 1 (be w nu))).mul (lin_ratio 0 (al w lam - 1))).mul
    (lin_inv (be w lam - 1))
  simp only [mul_one, mul_zero, add_zero] at h
  refine h.congr' ?_
  filter_upwards [eventually_gt_atTop 2] with j hj
  obtain ⟨e0, e1, -, e3, e4, e5, e6, -, -⟩ := facts w nu lam hj
  simp only [r1, A_sub1]
  simp only [A]
  field_simp

/-- The i = 2 ratio times j → 1: false, the limit is 0. -/
theorem wrong_lim_near2 (w nu lam : ℝ) (s : ℂ) :
    Tendsto (fun j : ℝ => (j : ℂ) * (cj w nu j * (2 * j - 3 + s) * r2 w nu lam j)) atTop (𝓝 1) := by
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

/-- j (1/(j + α) + 1/(j + β)) → 1: false, the limit is 2. -/
theorem wrong_lim_psi (w nu : ℝ) :
    Tendsto (fun j : ℝ => (j : ℂ) * (((j : ℂ) + al w nu)⁻¹ + ((j : ℂ) + be w nu)⁻¹)) atTop (𝓝 1) := by
  have h := (lin_ratio 0 (al w nu)).add (lin_ratio 0 (be w nu))
  norm_num at h
  refine h.congr fun j => ?_
  ring

/-- The de-mixing limit with λ and ν swapped: false at λ = 1, ν = 0, ω = 1, where the limit is i. -/
theorem wrong_lim_demix (w nu lam : ℝ) :
    Tendsto (fun j : ℝ => (j : ℂ) * (A w lam j / A w nu j - 1)) atTop (𝓝 (I * (nu - lam) * w)) := by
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

/-- The near-end limit −d_p d_q d_r/8: false at d = 1, where it is −1/4. -/
theorem wrong_lim_near (w nu lp lq lr : ℝ) (dp dq dr : ℂ) :
    Tendsto (fun j : ℝ => (j : ℂ) * near w nu lp lq lr dp dq dr j) atTop (𝓝 (-(dp * dq * dr) / 8)) := by
  have h := ((((lim_near1 w nu lr (I * lr * w)).const_mul (-(dp * dq / 8 * dr))).sub
    ((lim_r0 w nu).const_mul (dp * dq / 8 * dr))).sub
    ((lim_near2 w nu lr (I * lr * w)).const_mul (dp * dq * (T1 w lq + T1 w lp) / 16 * dr))).sub
    ((lim_r1 w nu lr).const_mul (dp * dq * (T1 w lq + T1 w lp) / 16 * dr))
  rw [show -(dp * dq / 8 * dr) * 1 - dp * dq / 8 * dr * 1 - dp * dq * (T1 w lq + T1 w lp) / 16 * dr * 0 -
    dp * dq * (T1 w lq + T1 w lp) / 16 * dr * 0 = -(dp * dq * dr) / 4 by ring] at h
  refine h.congr fun j => ?_
  simp only [near]
  ring

/-- A far-end term times j → 1: false, the limit is 0. -/
theorem wrong_lim_far (w nu : ℝ) (dp dq dr : ℂ) :
    Tendsto (fun j : ℝ => (j : ℂ) * far w nu dp dq dr j) atTop (𝓝 1) := by
  have h := ((lin_inv 1).mul (lim_r0 w nu)).const_mul (-(dr * dp * dq) / 8)
  simp only [zero_mul, mul_zero] at h
  refine h.congr' ?_
  filter_upwards [eventually_gt_atTop 2] with j hj
  obtain ⟨-, e1, -⟩ := facts w nu nu hj
  simp only [far]
  field_simp

/-- κ_E on the ψ term: false at ν = λ_r = 0, κ_ψ = 1, κ_E = 0, F² = d = 1, where the limit is 1. -/
theorem wrong_lim_single (w nu lr : ℝ) (hw : w ≠ 0) (kE kP F2 dr : ℂ) :
    Tendsto (fun j : ℝ => (j : ℂ) * single w nu lr kE kP F2 dr j) atTop
      (𝓝 ((if nu - lr = 0 then kE else kP) * F2 * dr)) := by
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

namespace Inputs

variable {ι : Type*} [Fintype ι] (M : Inputs ι) (w nu : ℝ)

/-- The reordered sum doubled: false for one index and f = 1. -/
theorem wrong_sum3_comm (f : ι → ι → ι → ℂ) : ∑ p, ∑ q, ∑ r, f p q r = 2 * ∑ r, ∑ p, ∑ q, f p q r :=
  calc ∑ p, ∑ q, ∑ r, f p q r = ∑ p, ∑ r, ∑ q, f p q r := Finset.sum_congr rfl fun _ _ => Finset.sum_comm
    _ = ∑ r, ∑ p, ∑ q, f p q r := Finset.sum_comm

/-- The limit 1 when the condition fails: false for c false, where the function is 0. -/
theorem wrong_tendsto_ite {c : Prop} [Decidable c] {f : ℝ → ℂ} {L : ℂ} (h : Tendsto f atTop (𝓝 L)) :
    Tendsto (fun j => if c then f j else 0) atTop (𝓝 (if c then L else 1)) := by
  split_ifs
  · exact h
  · exact tendsto_const_nhds

/-- The near-end limits sum to +F² d₀: false for `bg`, ν = 1, r = 0, family 1, where F² = 1/2, d₀ = −i and the sum is
i/2. -/
theorem wrong_sum_near_eq (fam : ℝ) (r : ι) :
    (∑ p, ∑ q, if M.adm nu p q r then (if M.lam r = fam then -(M.d p * M.d q * M.d r) / 4 else 0) else 0) =
      if M.lam r = fam then M.F2 nu r * M.d r else 0 := by
  split_ifs with hr
  · simp only [F2, Finset.sum_mul, ← Finset.sum_neg_distrib]
    refine Finset.sum_congr rfl fun p _ => Finset.sum_congr rfl fun q _ => ?_
    have e : M.adm nu p q r ↔ (M.ok (M.g p + M.g q + M.g r) = true ∧ M.lam p + M.lam q = nu - M.lam r) := by
      constructor <;> rintro ⟨h1, h2⟩ <;> exact ⟨h1, by linarith⟩
    split_ifs <;> first | ring1 | (exfalso; tauto)
  · simp

/-- κ_r − 2 in the limit: false for `bg`, ν = 1, family −1, κ = 1, where the limit is 0 and the claim is −i/4. -/
theorem wrong_tendsto_jC (hw : w ≠ 0) (kE kP : ℂ) (fam : ℝ) :
    Tendsto (fun j : ℝ => (j : ℂ) * M.C w nu kE kP fam j) atTop
      (𝓝 (∑ r, if M.lam r = fam then
        ((if nu - M.lam r = 0 then kP else kE) - 2) * M.F2 nu r * M.d r else 0)) := by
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

/-- Cancellation with κ_E = 2: false for `bg`, ν = 1, family −1, where the limit is −i/4. -/
theorem wrong_cancel (hw : w ≠ 0) (fam : ℝ) :
    Tendsto (fun j : ℝ => (j : ℂ) * M.C w nu 2 1 fam j) atTop (𝓝 0) := by
  simpa using M.tendsto_jC w nu hw 1 1 fam

/-- Cancellation along the integers with κ_E = 2: false for `bg`, ν = 1, family −1, where the limit is −i/4. -/
theorem wrong_cancel_nat (hw : w ≠ 0) (fam : ℝ) :
    Tendsto (fun j : ℕ => (j : ℂ) * M.C w nu 2 1 fam j) atTop (𝓝 0) := by
  simpa [Function.comp_def] using (M.cancel w nu hw fam).comp tendsto_natCast_atTop_atTop

end Inputs

/-- h1 with κ_E = 2: false at family −1, where the limit is −i/4. -/
theorem wrong_cancel_h1 (w : ℝ) (hw : w ≠ 0) (fam : ℝ) :
    Tendsto (fun j : ℝ => (j : ℂ) * bg.C w 1 2 1 fam j) atTop (𝓝 0) :=
  bg.cancel w 1 hw fam

/-- h3 with κ_E = 2: false at family 1, where the limit is i/4. -/
theorem wrong_cancel_h3 (w : ℝ) (hw : w ≠ 0) (fam : ℝ) :
    Tendsto (fun j : ℝ => (j : ℂ) * bg.C w 3 2 1 fam j) atTop (𝓝 0) :=
  bg.cancel w 3 hw fam

/-- The ν case with κ_E = 2: false at ν = 0, ω = 1, b₊ = p₋ = 1 and the other amplitudes 0, family −2, where the limit
is b₊² p₋/4 = 1/4. -/
theorem wrong_cancel_nu (nu w : ℝ) (hw : w ≠ 0) (bp bm pm p0 pp : ℂ) (fam : ℝ) :
    Tendsto (fun j : ℝ => (j : ℂ) * (nuIn nu bp bm pm p0 pp).C w nu 2 1 fam j) atTop (𝓝 0) :=
  (nuIn nu bp bm pm p0 pp).cancel w nu hw fam

/-- h1 de-mixing value i/8: false, the limit is −i/8. -/
theorem wrong_h1_demix (w : ℝ) (hw : w ≠ 0) :
    Tendsto (fun j : ℝ => (j : ℂ) * bg.C w 1 (3 / 2) 1 (-1) j) atTop (𝓝 (I / 8)) := by
  convert bg.tendsto_jC w 1 hw (3 / 2) 1 (-1) using 2
  simp [Inputs.F2, bg, Fin.sum_univ_two]
  norm_num
  ring

/-- h1 ψ value i/4: false, the limit is −i/4. -/
theorem wrong_h1_psi (w : ℝ) (hw : w ≠ 0) :
    Tendsto (fun j : ℝ => (j : ℂ) * bg.C w 1 1 (3 / 2) 1 j) atTop (𝓝 (I / 4)) := by
  convert bg.tendsto_jC w 1 hw 1 (3 / 2) 1 using 2
  simp [Inputs.F2, bg, Fin.sum_univ_two]
  norm_num
  ring

/-- h3 de-mixing value −i/8: false, the limit is i/8. -/
theorem wrong_h3_demix (w : ℝ) (hw : w ≠ 0) :
    Tendsto (fun j : ℝ => (j : ℂ) * bg.C w 3 (3 / 2) 1 1 j) atTop (𝓝 (-I / 8)) := by
  convert bg.tendsto_jC w 3 hw (3 / 2) 1 1 using 2
  simp [Inputs.F2, bg, Fin.sum_univ_two]
  norm_num
  ring

/-- F with κ_ψ = 2: false at ω = 0, J = 0, where the two sides differ by the ψ term −3i/4. -/
theorem wrong_h1_symF (w : ℝ) (J : ℂ) : bg.C w 1 1 2 1 J = symF w J := by
  have hT : ∀ l, A w l 0 = T1 w l := fun l => by simp [A, T1]
  simp [Inputs.C, Inputs.F2, Inputs.adm, bg, Fin.sum_univ_two, near, far, single, symF, r0, r1, r2, hT, al, be,
    cj]
  norm_num
  ring

/-- G with κ_E = 2: false at ω = 1, J = 0, where the two sides differ by (a⁻¹₀/a¹₀ − 1)/8 ≠ 0. -/
theorem wrong_h1_symG (w : ℝ) (J : ℂ) : bg.C w 1 2 1 (-1) J = symG w J := by
  have hT : ∀ l, A w l 0 = T1 w l := fun l => by simp [A, T1]
  simp [Inputs.C, Inputs.F2, Inputs.adm, bg, Fin.sum_univ_two, near, far, single, symG, r0, r1, r2, hT, al, be,
    cj]
  norm_num
  ring_nf
  simp only [Complex.inv_I]
  ring

end

end DSS.Route3Cancel
