import DSS.Route3Interior
import DSS.Route3Cancel

/-!
# P6 route 3: the split of the one-step model's increment (notes/P6_route3.md §10; #1135)

The one-step model of P6_route3.md §1 (`route3_cancel.py`'s `order3` and `dr_builder`) takes order-1 Kummer inputs
X^r_l = d₀^r T^{λ_r}_l (`Inputs`, `Xf`), with a filter on the total degree of a product. Its order-3 sequence runs
d̃_{j+1} = c^ν_j((2j + 1 + iνω) d̃_j − Ss_j) − Sd_j (`d3`), with the two convolutions Ss_j and Sd_j summed over the
admissible triples (`Inputs.adm`). The increment is ΔR_j/K_ν = R_{j+1} − R_j + ψ_j (`dR`), with
R_j = d̃_j/T^ν_j + Σ_r E_r X^r_j/T^ν_j, E_r = −F²_{ν−λ_r}/(i(ν − λ_r)ω) for λ_r ≠ ν and 0 for λ_r = ν (`E`), and
ψ_j = Σ_{λ_r = ν} (F²_0/2) d₀^r (1/(α_ν + j) + 1/(β_ν + j)) (`dpsi`).

What is proved, for any finite inputs, real ω and ν, and j ≥ 2:

1. `split_terms`: ΔR_j/K_ν is the near-end and far-end terms of every admissible triple times their ρ, plus the
   de-mixing or ψ term of every input times its ρ, plus the interior r_j (`rintM`), with `near`, `far` and `single` of
   `Route3Cancel.lean`. The steps are `split_sums` (the i = 1, 2 and i = j + 1 terms of both convolutions, apart from
   the interior `bI`), `triple` (their T ratios as ρ^λ_j times `r0`, `r1`, `r2`), `d3_step` and `single_step`.
2. `split_family`: grouped by label, ΔR_j/K_ν = Σ_λ C_λ(j) ρ^λ_j + r_j with row 19's C_λ (`Inputs.C`, `tail()`'s
   C_λ). `split_index`: grouped by input (`Cg`), which keeps two inputs of the same label apart.
3. `rintM_M3`, `split_M3`: for §10's inputs (+1, −1, μ) with amplitudes (−i, i, p), linear in p (`M3`), r_j is
   `Route3Interior.rint`.
4. `Cg_minus`, `Cg_plus`: for μ = ν − 2 the label −1, and for μ = ν + 2 the label +1, has coefficient 0.
5. `tail_split_minus`, `tail_split_zero`, `tail_split_plus`: §10's bounds |ΔR_j/K_ν| ≤ C_μ|p|ν/j² for the model, for
   ν ≥ 3 and j ≥ max(2ν, 10), from `tail_minus'`, `tail_zero'` and `tail_plus'`.

Not proved here (hypotheses of 5): §10.2's certified sups S_λ for the coefficients `Cg` (`hC`), and B6's
ν|ρ^{+1}_{j₀}| ≤ W at j₀ = max(2ν, 10) (`hW`), which `weight_pm` carries to every j ≥ j₀ and to the label −1. The
coefficients are grouped by input, as `route3_bound.py`'s families are for symbolic ν, so at ν = 3 the perturbation
μ = 1 keeps its own coefficient beside the background's +1.

Controls, false statements proved false: `control_j1`, `control_no_far` and `control_ok`.
-/

namespace DSS.Route3Split

open Complex Finset DSS.Route3 DSS.Route3Interior
open DSS.Route3Cancel (near far single r0 r1 r2 T1 Inputs)

noncomputable section

/-! ## The two notations of the Kummer factors -/

theorem al_eq (w lam : ℝ) : Route3Cancel.al w lam = alpha w lam := by
  simp only [Route3Cancel.al, alpha]; ring

theorem be_eq (w lam : ℝ) : Route3Cancel.be w lam = beta w lam := by
  simp only [Route3Cancel.be, beta]; ring

theorem A_eq (w lam : ℝ) {x : ℂ} {m : ℕ} (h : x = m) : Route3Cancel.A w lam x = a w lam m := by
  subst h; simp only [Route3Cancel.A, a, al_eq, be_eq]

theorem cj_eq (w nu : ℝ) (j : ℕ) : Route3Cancel.cj w nu (j : ℂ) = cj w nu j := by
  simp only [Route3Cancel.cj, cj, Complex.ofReal_natCast]; ring

theorem T_zero' (w lam : ℝ) : T w lam 0 = 1 := prod_range_zero _

theorem T_succ' (w lam : ℝ) (n : ℕ) : T w lam (n + 1) = T w lam n * a w lam n := prod_range_succ _ _

theorem T1_eq (w lam : ℝ) : T1 w lam = T w lam 1 := by
  simp only [T1, T, prod_range_one, a, al_eq, be_eq, Nat.cast_zero, zero_add, div_one]

/-! ## The ends of the two convolutions -/

theorem lapG_one (u v : ℕ → ℂ) : lapG u v 1 = u 0 * v 0 / 8 := by
  simp [lapG]

theorem lapG_two (u v : ℕ → ℂ) : lapG u v 2 = (u 0 * v 1 + u 1 * v 0) / 16 := by
  simp only [lapG, sum_range_succ, sum_range_zero]; push_cast; ring

theorem lapG_succ (u v : ℕ → ℂ) {j : ℕ} (hj : 1 ≤ j) :
    lapG u v (j + 1) = (u 0 * v j + u j * v 0 + ∑ l ∈ Ioo 0 j, u l * v (j - l)) / (8 * ((j : ℂ) + 1)) := by
  have hr : range (j + 1) = insert 0 (insert j (Ioo 0 j)) := by
    ext l; simp only [mem_range, mem_insert, mem_Ioo]; omega
  have m0 : (0 : ℕ) ∉ insert j (Ioo 0 j) := by simp only [mem_insert, mem_Ioo]; omega
  have m1 : j ∉ Ioo 0 j := by simp only [mem_Ioo]; omega
  rw [lapG, hr, sum_insert m0, sum_insert m1]
  simp only [Nat.add_sub_cancel, Nat.sub_zero, Nat.sub_self]
  push_cast; ring

/-- Both convolutions of a triple, split into the interior `bI` and the near-end (i = 1, 2) and far-end
(i = j + 1 at l = 0 and l = j) terms. -/
theorem split_sums (c : ℂ) (w lr : ℝ) (u v z : ℕ → ℂ) {j : ℕ} (hj : 2 ≤ j) :
    c * ∑ i ∈ Icc 1 j, lapG u v i * ((2 * ((j - i : ℕ) : ℂ) + 1 + lr * w * I) * z (j - i))
        + ∑ i ∈ Icc 1 (j + 1), lapG u v i * z (j + 1 - i)
      = bI c w lr u v z j
        + c * (u 0 * v 0 / 8) * ((2 * ((j - 1 : ℕ) : ℂ) + 1 + lr * w * I) * z (j - 1))
        + c * ((u 0 * v 1 + u 1 * v 0) / 16) * ((2 * ((j - 2 : ℕ) : ℂ) + 1 + lr * w * I) * z (j - 2))
        + u 0 * v 0 / 8 * z j + (u 0 * v 1 + u 1 * v 0) / 16 * z (j - 1)
        + (u 0 * v j + u j * v 0) / (8 * ((j : ℂ) + 1)) * z 0 := by
  have h1 : Icc 1 j = insert 1 (insert 2 (Icc 3 j)) := by
    ext i; simp only [mem_insert, mem_Icc]; omega
  have h2 : Icc 1 (j + 1) = insert 1 (insert 2 (insert (j + 1) (Icc 3 j))) := by
    ext i; simp only [mem_insert, mem_Icc]; omega
  have m1 : (1 : ℕ) ∉ insert 2 (Icc 3 j) := by simp only [mem_insert, mem_Icc]; omega
  have m2 : (2 : ℕ) ∉ Icc 3 j := by simp only [mem_Icc]; omega
  have m3 : (1 : ℕ) ∉ insert 2 (insert (j + 1) (Icc 3 j)) := by simp only [mem_insert, mem_Icc]; omega
  have m4 : (2 : ℕ) ∉ insert (j + 1) (Icc 3 j) := by simp only [mem_insert, mem_Icc]; omega
  have m5 : j + 1 ∉ Icc 3 j := by simp only [mem_Icc]; omega
  rw [h1, h2, sum_insert m1, sum_insert m2, sum_insert m3, sum_insert m4, sum_insert m5, lapG_one, lapG_two,
    lapG_succ u v (by omega : 1 ≤ j), Nat.add_sub_cancel, Nat.sub_self, show j + 1 - 2 = j - 1 by omega, bI]
  ring

/-- X^r_l = d₀^r T^{λ_r}_l, an order-1 Kummer input. -/
def Xf (d : ℂ) (w lam : ℝ) (l : ℕ) : ℂ := d * T w lam l

/-- **One triple.** For j ≥ 2, −(c^ν_j Σ_{1≤i≤j} g_i s_{j−i} + Σ_{1≤i≤j+1} g_i X^r_{j+1−i})/T^ν_{j+1} is the near-end
term times ρ^{λ_r}_j, the two far-end terms times ρ^{λ_q}_j and ρ^{λ_p}_j, and the interior −bI/T^ν_{j+1}. -/
theorem triple (w nu lp lq lr : ℝ) (dp dq dr : ℂ) {j : ℕ} (hj : 2 ≤ j) :
    -(cj w nu j * ∑ i ∈ Icc 1 j, lapG (Xf dp w lp) (Xf dq w lq) i
          * ((2 * ((j - i : ℕ) : ℂ) + 1 + lr * w * I) * Xf dr w lr (j - i))
        + ∑ i ∈ Icc 1 (j + 1), lapG (Xf dp w lp) (Xf dq w lq) i * Xf dr w lr (j + 1 - i)) / T w nu (j + 1)
      = near w nu lp lq lr dp dq dr j * rho w lr nu j + far w nu dp dq dr j * rho w lq nu j
        + far w nu dp dq dr j * rho w lp nu j
        - bI (cj w nu j) w lr (Xf dp w lp) (Xf dq w lq) (Xf dr w lr) j / T w nu (j + 1) := by
  rw [split_sums _ _ _ _ _ _ hj]
  obtain ⟨k, rfl⟩ : ∃ k, j = k + 2 := ⟨j - 2, by omega⟩
  have e1 : ((k + 2 : ℕ) : ℂ) - 1 = ((k + 1 : ℕ) : ℂ) := by push_cast; ring
  have e2 : ((k + 2 : ℕ) : ℂ) - 2 = ((k : ℕ) : ℂ) := by push_cast; ring
  simp only [near, far, r0, r1, r2, rho, T1_eq, A_eq w nu (rfl : ((k + 2 : ℕ) : ℂ) = _), A_eq w lr e1,
    A_eq w lr e2, ← cj_eq, show k + 2 - 1 = k + 1 by omega, show k + 2 - 2 = k by omega, Xf, T_zero']
  generalize bI (Route3Cancel.cj w nu ((k + 2 : ℕ) : ℂ)) w lr (Xf dp w lp) (Xf dq w lq) (Xf dr w lr) (k + 2) = B
  rw [T_succ' w nu (k + 2), T_succ' w lr (k + 1), T_succ' w lr k]
  have h1 := a_ne w nu (k + 2)
  have h2 := a_ne w lr (k + 1)
  have h3 := a_ne w lr k
  have h4 := T_ne w nu (k + 2)
  have h5 := T_ne w lr k
  have h6 : ((k + 2 : ℕ) : ℂ) + 1 ≠ 0 := by exact_mod_cast (k + 2).succ_ne_zero
  generalize Route3Cancel.cj w nu ((k + 2 : ℕ) : ℂ) = c
  field_simp
  push_cast
  ring

/-! ## The one-step model (`route3_cancel.py`'s `order3` and `dr_builder`) -/

variable {ι : Type*} [Fintype ι]

/-- The first convolution of the order-3 forcing, Σ_τ Σ_{1≤i≤j} g^τ_i s^τ_{j−i} over the admissible triples τ, with
g^τ = `lapG` of the inputs p, q and s^τ_l = (2l + 1 + iλ_r ω) X^r_l. -/
def Ss (M : Inputs ι) (w nu : ℝ) (j : ℕ) : ℂ :=
  ∑ p, ∑ q, ∑ r, if M.adm nu p q r then
      ∑ i ∈ Icc 1 j, lapG (Xf (M.d p) w (M.lam p)) (Xf (M.d q) w (M.lam q)) i
        * ((2 * ((j - i : ℕ) : ℂ) + 1 + M.lam r * w * I) * Xf (M.d r) w (M.lam r) (j - i))
    else 0

/-- The second convolution, Σ_τ Σ_{1≤i≤j+1} g^τ_i X^r_{j+1−i}. -/
def Sd (M : Inputs ι) (w nu : ℝ) (j : ℕ) : ℂ :=
  ∑ p, ∑ q, ∑ r, if M.adm nu p q r then
      ∑ i ∈ Icc 1 (j + 1), lapG (Xf (M.d p) w (M.lam p)) (Xf (M.d q) w (M.lam q)) i * Xf (M.d r) w (M.lam r) (j + 1 - i)
    else 0

/-- The order-3 sequence d̃⁽³⁾ of target ν: d̃_0 = 0, d̃_{j+1} = c^ν_j ((2j + 1 + iνω) d̃_j − Ss_j) − Sd_j. -/
def d3 (M : Inputs ι) (w nu : ℝ) : ℕ → ℂ
  | 0 => 0
  | j + 1 => cj w nu j * ((2 * (j : ℂ) + 1 + nu * w * I) * d3 M w nu j - Ss M w nu j) - Sd M w nu j

/-- The de-mixing coefficient E_r = −F²_{ν−λ_r}/(i(ν − λ_r)ω) of input r, 0 when λ_r = ν. -/
def E (M : Inputs ι) (w nu : ℝ) (r : ι) : ℂ :=
  if nu - M.lam r = 0 then 0 else -M.F2 nu r / (I * (nu - M.lam r) * w)

/-- R_j/K_ν without the ψ part's j-independent constant: d̃_j/T^ν_j + Σ_r E_r X^r_j/T^ν_j. -/
def R (M : Inputs ι) (w nu : ℝ) (j : ℕ) : ℂ :=
  d3 M w nu j / T w nu j + ∑ r, E M w nu r * Xf (M.d r) w (M.lam r) j / T w nu j

/-- The increment of the ψ normalisation: Σ_{λ_r = ν} (F²_0/2) d₀^r (1/(α_ν + j) + 1/(β_ν + j)). -/
def dpsi (M : Inputs ι) (w nu : ℝ) (j : ℕ) : ℂ :=
  ∑ r, if M.lam r = nu then M.F2 nu r / 2 * M.d r * (((j : ℂ) + alpha w nu)⁻¹ + ((j : ℂ) + beta w nu)⁻¹) else 0

/-- ΔR_j/K_ν = R_{j+1} − R_j + Δψ_j, `dr_builder`'s DR. -/
def dR (M : Inputs ι) (w nu : ℝ) (j : ℕ) : ℂ := R M w nu (j + 1) - R M w nu j + dpsi M w nu j

/-- The interior of the model, −(1/T^ν_{j+1}) Σ_τ bI_τ over the admissible triples. -/
def rintM (M : Inputs ι) (w nu : ℝ) (j : ℕ) : ℂ :=
  -(∑ p, ∑ q, ∑ r, if M.adm nu p q r then
      bI (cj w nu j) w (M.lam r) (Xf (M.d p) w (M.lam p)) (Xf (M.d q) w (M.lam q)) (Xf (M.d r) w (M.lam r)) j
    else 0) / T w nu (j + 1)

/-- c^ν_j (2j + 1 + iνω) = a^ν_j. -/
theorem cj_mul (w nu : ℝ) (j : ℕ) : cj w nu j * (2 * (j : ℂ) + 1 + nu * w * I) = a w nu j := by
  have h : (j : ℂ) + 1 ≠ 0 := by exact_mod_cast j.succ_ne_zero
  simp only [cj, a, alpha, beta, Complex.ofReal_natCast]
  field_simp
  ring

/-- **The step of d̃/T^ν:** d̃_{j+1}/T^ν_{j+1} − d̃_j/T^ν_j = −(c^ν_j Ss_j + Sd_j)/T^ν_{j+1}. -/
theorem d3_step (M : Inputs ι) (w nu : ℝ) (j : ℕ) :
    d3 M w nu (j + 1) / T w nu (j + 1) - d3 M w nu j / T w nu j
      = -(cj w nu j * Ss M w nu j + Sd M w nu j) / T w nu (j + 1) := by
  have h1 := a_ne w nu j
  have h2 := T_ne w nu j
  have hc := cj_mul w nu j
  rw [d3, T_succ']
  field_simp
  linear_combination d3 M w nu j * hc

/-- **The de-mixing and ψ terms of input r** add up to `single` times ρ^{λ_r}_j (κ_E = κ_ψ = 1). -/
theorem single_step (M : Inputs ι) (w nu : ℝ) (j : ℕ) (r : ι) :
    E M w nu r * Xf (M.d r) w (M.lam r) (j + 1) / T w nu (j + 1) - E M w nu r * Xf (M.d r) w (M.lam r) j / T w nu j
      + (if M.lam r = nu then M.F2 nu r / 2 * M.d r * (((j : ℂ) + alpha w nu)⁻¹ + ((j : ℂ) + beta w nu)⁻¹)
        else 0)
      = single w nu (M.lam r) 1 1 (M.F2 nu r) (M.d r) j * rho w (M.lam r) nu j := by
  have h1 := a_ne w nu j
  have h2 := T_ne w nu j
  have h3 := a_ne w (M.lam r) j
  simp only [E, single, rho, Xf, T_succ', A_eq w _ (rfl : (j : ℂ) = _), al_eq, be_eq]
  split_ifs with h0 h0'
  · rw [show M.lam r = nu by linarith]
    field_simp
    ring
  · exact absurd (by linarith) h0'
  · exact absurd (by linarith) h0
  · field_simp
    ring

/-- −(c Σ_τ A_τ + Σ_τ B_τ)/x = Σ_τ C_τ − (Σ_τ D_τ)/x over the admissible triples, when each τ satisfies it. -/
theorem sum3_comb (M : Inputs ι) (nu : ℝ) (c x : ℂ) (f g h k : ι → ι → ι → ℂ)
    (H : ∀ p q r, M.adm nu p q r → -(c * f p q r + g p q r) / x = h p q r - k p q r / x) :
    -(c * (∑ p, ∑ q, ∑ r, if M.adm nu p q r then f p q r else 0)
        + ∑ p, ∑ q, ∑ r, if M.adm nu p q r then g p q r else 0) / x
      = (∑ p, ∑ q, ∑ r, if M.adm nu p q r then h p q r else 0)
        + -(∑ p, ∑ q, ∑ r, if M.adm nu p q r then k p q r else 0) / x := by
  simp only [mul_sum, ← sum_add_distrib, neg_div, sum_div, ← sum_neg_distrib]
  refine sum_congr rfl fun p _ => sum_congr rfl fun q _ => sum_congr rfl fun r _ => ?_
  split_ifs with hA
  · have := H p q r hA
    rw [neg_div] at this
    rw [this]
    ring
  · simp

/-- **The split of the one-step model's increment.** For j ≥ 2 and any inputs, ΔR_j/K_ν is the sum over the
admissible triples of the near-end term times ρ^{λ_r}_j and the two far-end terms times ρ^{λ_q}_j and ρ^{λ_p}_j, plus
the de-mixing or ψ term of each input times ρ^{λ_r}_j, plus the interior `rintM`. -/
theorem split_terms (M : Inputs ι) (w nu : ℝ) {j : ℕ} (hj : 2 ≤ j) :
    dR M w nu j
      = (∑ p, ∑ q, ∑ r, if M.adm nu p q r then
            near w nu (M.lam p) (M.lam q) (M.lam r) (M.d p) (M.d q) (M.d r) j * rho w (M.lam r) nu j
              + far w nu (M.d p) (M.d q) (M.d r) j * rho w (M.lam q) nu j
              + far w nu (M.d p) (M.d q) (M.d r) j * rho w (M.lam p) nu j
          else 0)
        + ∑ r, single w nu (M.lam r) 1 1 (M.F2 nu r) (M.d r) j * rho w (M.lam r) nu j
        + rintM M w nu j := by
  have e : dR M w nu j = (d3 M w nu (j + 1) / T w nu (j + 1) - d3 M w nu j / T w nu j)
      + ∑ r, (E M w nu r * Xf (M.d r) w (M.lam r) (j + 1) / T w nu (j + 1)
          - E M w nu r * Xf (M.d r) w (M.lam r) j / T w nu j
          + (if M.lam r = nu then M.F2 nu r / 2 * M.d r * (((j : ℂ) + alpha w nu)⁻¹ + ((j : ℂ) + beta w nu)⁻¹)
            else 0)) := by
    simp only [dR, R, dpsi, sum_add_distrib, sum_sub_distrib]
    ring
  rw [e, d3_step, Ss, Sd, sum3_comb M nu _ _ _ _ _ _ fun p q r _ => triple w nu (M.lam p) (M.lam q) (M.lam r)
    (M.d p) (M.d q) (M.d r) hj]
  simp only [single_step, rintM]
  ring

/-! ## Grouping the terms into families -/

/-- The coefficient of the group k when the inputs are grouped by φ : ι → κ (κ_E = κ_ψ = 1): `Inputs.C` with the
condition λ_r = λ replaced by φ r = k. -/
def Cg {κ : Type*} [DecidableEq κ] (M : Inputs ι) (w nu : ℝ) (φ : ι → κ) (k : κ) (J : ℂ) : ℂ :=
  (∑ p, ∑ q, ∑ r, if M.adm nu p q r then
      (if φ r = k then near w nu (M.lam p) (M.lam q) (M.lam r) (M.d p) (M.d q) (M.d r) J else 0)
        + (if φ q = k then far w nu (M.d p) (M.d q) (M.d r) J else 0)
        + (if φ p = k then far w nu (M.d p) (M.d q) (M.d r) J else 0)
    else 0)
  + ∑ r, if φ r = k then single w nu (M.lam r) 1 1 (M.F2 nu r) (M.d r) J else 0

/-- Grouped by label, `Cg` is row 19's C_λ. -/
theorem Cg_lam (M : Inputs ι) (w nu fam : ℝ) (J : ℂ) : Cg M w nu M.lam fam J = M.C w nu 1 1 fam J := rfl

/-- Σ_{k ∈ S} Σ_p Σ_q Σ_r = Σ_p Σ_q Σ_r Σ_{k ∈ S}. -/
theorem sum4_comm {κ : Type*} (S : Finset κ) (G : κ → ι → ι → ι → ℂ) :
    ∑ k ∈ S, ∑ p, ∑ q, ∑ r, G k p q r = ∑ p, ∑ q, ∑ r, ∑ k ∈ S, G k p q r :=
  calc ∑ k ∈ S, ∑ p, ∑ q, ∑ r, G k p q r = ∑ p, ∑ k ∈ S, ∑ q, ∑ r, G k p q r := sum_comm
    _ = ∑ p, ∑ q, ∑ k ∈ S, ∑ r, G k p q r := sum_congr rfl fun _ _ => sum_comm
    _ = ∑ p, ∑ q, ∑ r, ∑ k ∈ S, G k p q r := sum_congr rfl fun _ _ => sum_congr rfl fun _ _ => sum_comm

/-- **Regrouping.** If every input's group lies in S and ρ' (φ r) is the ratio of input r, the terms of
`split_terms` add up to Σ_{k ∈ S} `Cg` k ρ'_k. -/
theorem regroup {κ : Type*} [DecidableEq κ] (M : Inputs ι) (w nu : ℝ) (φ : ι → κ) (S : Finset κ)
    (hS : ∀ r, φ r ∈ S) (ρ' : κ → ℂ) (J : ℂ) :
    (∑ p, ∑ q, ∑ r, if M.adm nu p q r then
          near w nu (M.lam p) (M.lam q) (M.lam r) (M.d p) (M.d q) (M.d r) J * ρ' (φ r)
            + far w nu (M.d p) (M.d q) (M.d r) J * ρ' (φ q)
            + far w nu (M.d p) (M.d q) (M.d r) J * ρ' (φ p)
        else 0)
      + ∑ r, single w nu (M.lam r) 1 1 (M.F2 nu r) (M.d r) J * ρ' (φ r)
      = ∑ k ∈ S, Cg M w nu φ k J * ρ' k := by
  have hk : ∀ (r : ι) (v : ℂ), ∑ k ∈ S, (if φ r = k then v else 0) * ρ' k = v * ρ' (φ r) := by
    intro r v
    simp only [ite_mul, zero_mul]
    rw [sum_ite_eq]
    simp only [hS r, ↓reduceIte]
  simp only [Cg, add_mul, sum_add_distrib, sum_mul]
  congr 1
  · rw [sum4_comm]
    refine sum_congr rfl fun p _ => sum_congr rfl fun q _ => sum_congr rfl fun r _ => ?_
    split_ifs
    · simp only [add_mul, sum_add_distrib, hk]
    · simp
  · rw [sum_comm]
    exact sum_congr rfl fun r _ => (hk r _).symm

/-- **The split by label families:** ΔR_j/K_ν = Σ_λ C_λ(j) ρ^λ_j + r_j for j ≥ 2, with row 19's C_λ (`Inputs.C`, κ_E
= κ_ψ = 1) over any finite set S of labels that holds every input's, and r_j = `rintM`. -/
theorem split_family (M : Inputs ι) (w nu : ℝ) (S : Finset ℝ) (hS : ∀ r, M.lam r ∈ S) {j : ℕ} (hj : 2 ≤ j) :
    dR M w nu j = ∑ fam ∈ S, M.C w nu 1 1 fam j * rho w fam nu j + rintM M w nu j := by
  rw [split_terms M w nu hj, regroup M w nu M.lam S hS (fun fam => rho w fam nu j)]
  rfl

/-- **The split by inputs:** ΔR_j/K_ν = Σ_r C_r(j) ρ^{λ_r}_j + r_j for j ≥ 2, one coefficient per input
(`Cg` grouped by the identity), which stays apart from another input's when their labels agree. -/
theorem split_index [DecidableEq ι] (M : Inputs ι) (w nu : ℝ) {j : ℕ} (hj : 2 ≤ j) :
    dR M w nu j = ∑ r, Cg M w nu id r j * rho w (M.lam r) nu j + rintM M w nu j := by
  rw [split_terms M w nu hj]
  exact congrArg (· + rintM M w nu j) (regroup M w nu id univ (fun r => mem_univ r) (fun r => rho w (M.lam r) nu j) j)

/-! ## The model of P6_route3.md §10: background ±1 and one perturbation μ -/

/-- The inputs of `rint`: labels (1, −1, μ), amplitudes (−i, i, p), degrees (0, 0, 1), products linear in p. -/
def M3 (mu : ℝ) (p : ℂ) : Inputs (Fin 3) := ⟨lab mu, amp p, deg, fun n => decide (n = 1)⟩

theorem adm_M3 (nu mu : ℝ) (p : ℂ) (a b c : Fin 3) : (M3 mu p).adm nu a b c ↔ (a, b, c) ∈ trip nu mu := by
  simp only [Inputs.adm, M3, mem_trip, decide_eq_true_eq]
  exact and_comm

/-- **r_j is `rint`:** the model's interior with the inputs `M3` is `Route3Interior.rint`. -/
theorem rintM_M3 (w nu mu : ℝ) (p : ℂ) (j : ℕ) : rintM (M3 mu p) w nu j = rint w nu mu p j := by
  simp only [rintM, rint, trip, sum_filter, Fintype.sum_prod_type]
  congr 2
  refine sum_congr rfl fun a _ => sum_congr rfl fun b _ => sum_congr rfl fun c _ => ?_
  have h := adm_M3 nu mu p a b c
  rw [mem_trip] at h
  split_ifs with h1 h2 h2
  · rfl
  · exact absurd (h.1 h1) h2
  · exact absurd (h.2 h2) h1
  · rfl

/-- **The model of §10 splits into its three families and `rint`:** for j ≥ 2,
ΔR_j/K_ν = C₊(j) ρ^{1}_j + C₋(j) ρ^{−1}_j + C_μ(j) ρ^μ_j + r_j with r_j = `rint`, one coefficient per input. -/
theorem split_M3 (w nu mu : ℝ) (p : ℂ) {j : ℕ} (hj : 2 ≤ j) :
    dR (M3 mu p) w nu j = Cg (M3 mu p) w nu id 0 j * rho w 1 nu j + Cg (M3 mu p) w nu id 1 j * rho w (-1) nu j
      + Cg (M3 mu p) w nu id 2 j * rho w mu nu j + rint w nu mu p j := by
  rw [split_index _ w nu hj, rintM_M3, Fin.sum_univ_three]
  rfl

/-! ## The coefficients that vanish -/

/-- A triple of μ = ν − 2 holds no input 1 (label −1). -/
theorem adm_minus (nu : ℝ) (p : ℂ) (a b c : Fin 3) (h : (M3 (nu - 2) p).adm nu a b c) : a ≠ 1 ∧ b ≠ 1 ∧ c ≠ 1 := by
  rw [adm_M3, trip_minus] at h
  simp only [mem_insert, mem_singleton, Prod.mk.injEq] at h
  rcases h with ⟨rfl, rfl, rfl⟩ | ⟨rfl, rfl, rfl⟩ | ⟨rfl, rfl, rfl⟩ <;> decide

/-- A triple of μ = ν + 2 holds no input 0 (label +1). -/
theorem adm_plus (nu : ℝ) (p : ℂ) (a b c : Fin 3) (h : (M3 (nu + 2) p).adm nu a b c) : a ≠ 0 ∧ b ≠ 0 ∧ c ≠ 0 := by
  rw [adm_M3, trip_plus] at h
  simp only [mem_insert, mem_singleton, Prod.mk.injEq] at h
  rcases h with ⟨rfl, rfl, rfl⟩ | ⟨rfl, rfl, rfl⟩ | ⟨rfl, rfl, rfl⟩ <;> decide

theorem F2_minus (nu : ℝ) (p : ℂ) : (M3 (nu - 2) p).F2 nu 1 = 0 := by
  refine sum_eq_zero fun a _ => sum_eq_zero fun b _ => ?_
  fin_cases a <;> fin_cases b <;> simp [M3, lab, deg] <;> intro h <;> linarith

theorem F2_plus (nu : ℝ) (p : ℂ) : (M3 (nu + 2) p).F2 nu 0 = 0 := by
  refine sum_eq_zero fun a _ => sum_eq_zero fun b _ => ?_
  fin_cases a <;> fin_cases b <;> simp [M3, lab, deg] <;> intro h <;> linarith

theorem single_F2_zero (w nu lr : ℝ) (kE kP dr J : ℂ) : single w nu lr kE kP 0 dr J = 0 := by
  simp [single]

/-- μ = ν − 2: the label −1 has no coefficient. -/
theorem Cg_minus (w nu : ℝ) (p J : ℂ) : Cg (M3 (nu - 2) p) w nu id 1 J = 0 := by
  have h0 : ∀ a b c : Fin 3, (if (M3 (nu - 2) p).adm nu a b c then
      (if id c = 1 then near w nu ((M3 (nu - 2) p).lam a) ((M3 (nu - 2) p).lam b) ((M3 (nu - 2) p).lam c)
          ((M3 (nu - 2) p).d a) ((M3 (nu - 2) p).d b) ((M3 (nu - 2) p).d c) J else 0)
        + (if id b = 1 then far w nu ((M3 (nu - 2) p).d a) ((M3 (nu - 2) p).d b) ((M3 (nu - 2) p).d c) J else 0)
        + (if id a = 1 then far w nu ((M3 (nu - 2) p).d a) ((M3 (nu - 2) p).d b) ((M3 (nu - 2) p).d c) J else 0)
      else 0) = 0 := by
    intro a b c
    by_cases h : (M3 (nu - 2) p).adm nu a b c
    · obtain ⟨ha, hb, hc⟩ := adm_minus nu p a b c h
      simp only [id, ha, hb, hc, ↓reduceIte, add_zero, ite_self]
    · exact ite_eq_right h
  rw [Cg, sum_eq_zero fun a _ => sum_eq_zero fun b _ => sum_eq_zero fun c _ => h0 a b c, zero_add]
  simp [F2_minus, single_F2_zero]

/-- μ = ν + 2: the label +1 has no coefficient. -/
theorem Cg_plus (w nu : ℝ) (p J : ℂ) : Cg (M3 (nu + 2) p) w nu id 0 J = 0 := by
  have h0 : ∀ a b c : Fin 3, (if (M3 (nu + 2) p).adm nu a b c then
      (if id c = 0 then near w nu ((M3 (nu + 2) p).lam a) ((M3 (nu + 2) p).lam b) ((M3 (nu + 2) p).lam c)
          ((M3 (nu + 2) p).d a) ((M3 (nu + 2) p).d b) ((M3 (nu + 2) p).d c) J else 0)
        + (if id b = 0 then far w nu ((M3 (nu + 2) p).d a) ((M3 (nu + 2) p).d b) ((M3 (nu + 2) p).d c) J else 0)
        + (if id a = 0 then far w nu ((M3 (nu + 2) p).d a) ((M3 (nu + 2) p).d b) ((M3 (nu + 2) p).d c) J else 0)
      else 0) = 0 := by
    intro a b c
    by_cases h : (M3 (nu + 2) p).adm nu a b c
    · obtain ⟨ha, hb, hc⟩ := adm_plus nu p a b c h
      simp only [id, ha, hb, hc, ↓reduceIte, add_zero, ite_self]
    · exact ite_eq_right h
  rw [Cg, sum_eq_zero fun a _ => sum_eq_zero fun b _ => sum_eq_zero fun c _ => h0 a b c, zero_add]
  simp [F2_plus, single_F2_zero]

/-! ## The tail bounds of §10.2 for the model itself -/

theorem rho_self (w nu : ℝ) (j : ℕ) : rho w nu nu j = 1 := div_self (T_ne w nu j)

/-- **B6 carried to every j ≥ j₀ (by B2(i)), for both background labels.** From ν|ρ^{+1}_{j₀}| ≤ W at
j₀ = max(2ν, 10), as B6 states it, |ρ^{±1}_j| ν² ≤ W ν for j ≥ j₀. -/
theorem weight_pm (nu j : ℕ) (hnu : 1 ≤ nu) (hjn : max (2 * nu) 10 ≤ j) {s : ℝ} (hs : |s| = 1)
    (hW : (nu : ℝ) * ‖rho ω 1 nu (max (2 * nu) 10)‖ ≤ Wsup) :
    ‖rho ω s nu j‖ * (nu : ℝ) ^ 2 ≤ Wsup * nu := by
  have hnu' : (1 : ℝ) ≤ nu := by exact_mod_cast hnu
  have e : ‖rho ω s nu j‖ = ‖rho ω 1 nu j‖ := by
    simp only [rho, norm_div, norm_T_pm ω s hs, norm_T_pm ω 1 abs_one]
  have hm : ‖rho ω 1 nu j‖ ≤ ‖rho ω 1 nu (max (2 * nu) 10)‖ :=
    B2_anti ω 1 nu (by rw [abs_one, abs_of_nonneg (by linarith)]; exact hnu') hjn
  rw [e]
  nlinarith [norm_nonneg (rho ω 1 nu j)]

/-- **The tail bound of μ = ν − 2 for the model:** |ΔR_j/K_ν| ≤ 28.4492 |p| ν/j² for ν ≥ 3 and j ≥ max(2ν, 10),
given §10.2's certified sups of the families ν − 2 and +1 (`hC`) and B6's W at j₀ (`hW`). -/
theorem tail_split_minus (nu j : ℕ) (p : ℝ) (hnu : 3 ≤ nu) (hj : 10 ≤ j) (hjn : 2 * nu ≤ j)
    (hC : ∀ i, ‖![Cg (M3 ((nu : ℝ) - 2) p) ω nu id 2 j, Cg (M3 ((nu : ℝ) - 2) p) ω nu id 0 j] i‖
      ≤ ![56383 / 100000, 92291 / 100000] i * |p| * (nu : ℝ) ^ ![1, 2] i / (j : ℝ) ^ 2)
    (hW : (nu : ℝ) * ‖rho ω 1 nu (max (2 * nu) 10)‖ ≤ Wsup) :
    ‖dR (M3 ((nu : ℝ) - 2) p) ω nu j‖ ≤ 284492 / 10000 * |p| * nu / (j : ℝ) ^ 2 := by
  have hρ : ∀ i, ‖![rho ω ((nu : ℝ) - 2) nu j, rho ω 1 nu j] i‖ * (nu : ℝ) ^ ![1, 2] i ≤ ![1, Wsup] i * nu := by
    intro i
    fin_cases i
    · have := weight_minus ω nu (by exact_mod_cast (by omega : 1 ≤ nu)) j
      simp only [Fin.zero_eta, Fin.isValue, Matrix.cons_val_zero, pow_one, one_mul]
      nlinarith [(Nat.cast_nonneg nu : (0 : ℝ) ≤ nu)]
    · simpa using weight_pm nu j (by omega) (max_le hjn hj) abs_one hW
  rw [split_M3 _ _ _ _ (by omega : 2 ≤ j), Cg_minus, zero_mul, add_zero]
  convert tail_minus' nu j p hnu hj hjn _ _ hC hρ using 2
  simp only [Fin.sum_univ_two, Matrix.cons_val_zero, Matrix.cons_val_one]
  ring

/-- **The tail bound of μ = ν for the model:** |ΔR_j/K_ν| ≤ 56.8735 |p| ν/j² for ν ≥ 3 and j ≥ max(2ν, 10),
given §10.2's certified sups of the families ν, −1 and +1 (`hC`) and B6's W at j₀ (`hW`). -/
theorem tail_split_zero (nu j : ℕ) (p : ℝ) (hnu : 3 ≤ nu) (hj : 10 ≤ j) (hjn : 2 * nu ≤ j)
    (hC : ∀ i, ‖![Cg (M3 (nu : ℝ) p) ω nu id 2 j, Cg (M3 (nu : ℝ) p) ω nu id 1 j, Cg (M3 (nu : ℝ) p) ω nu id 0 j] i‖
      ≤ ![11028 / 10000, 10454 / 10000, 95300 / 100000] i * |p| * (nu : ℝ) ^ ![1, 2, 2] i / (j : ℝ) ^ 2)
    (hW : (nu : ℝ) * ‖rho ω 1 nu (max (2 * nu) 10)‖ ≤ Wsup) :
    ‖dR (M3 (nu : ℝ) p) ω nu j‖ ≤ 568735 / 10000 * |p| * nu / (j : ℝ) ^ 2 := by
  have hρ : ∀ i, ‖![rho ω nu nu j, rho ω (-1) nu j, rho ω 1 nu j] i‖ * (nu : ℝ) ^ ![1, 2, 2] i
      ≤ ![1, Wsup, Wsup] i * nu := by
    intro i
    fin_cases i
    · simp [rho_self]
    · simpa using weight_pm nu j (by omega) (max_le hjn hj) (by rw [abs_neg, abs_one]) hW
    · simpa using weight_pm nu j (by omega) (max_le hjn hj) abs_one hW
  rw [split_M3 _ _ _ _ (by omega : 2 ≤ j)]
  convert tail_zero' nu j p hnu hj hjn _ _ hC hρ using 2
  simp only [Fin.sum_univ_three, Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val_two, Matrix.head_cons,
    Matrix.tail_cons]
  ring

/-- **The tail bound of μ = ν + 2 for the model:** |ΔR_j/K_ν| ≤ 4766110 |p| ν/j² for ν ≥ 3 and j ≥ max(2ν, 10),
given §10.2's certified sups of the families ν + 2 and −1 (`hC`) and B6's W at j₀ (`hW`); P is B2(ii)'s `P_le`. -/
theorem tail_split_plus (nu j : ℕ) (p : ℝ) (hnu : 3 ≤ nu) (hj : 10 ≤ j) (hjn : 2 * nu ≤ j)
    (hC : ∀ i, ‖![Cg (M3 ((nu : ℝ) + 2) p) ω nu id 2 j, Cg (M3 ((nu : ℝ) + 2) p) ω nu id 1 j] i‖
      ≤ ![11776 / 10000, 26324 / 10000] i * |p| * (nu : ℝ) ^ ![1, 2] i / (j : ℝ) ^ 2)
    (hW : (nu : ℝ) * ‖rho ω 1 nu (max (2 * nu) 10)‖ ≤ Wsup) :
    ‖dR (M3 ((nu : ℝ) + 2) p) ω nu j‖ ≤ 4766110 * |p| * nu / (j : ℝ) ^ 2 := by
  have hρ : ∀ i, ‖![rho ω ((nu : ℝ) + 2) nu j, rho ω (-1) nu j] i‖ * (nu : ℝ) ^ ![1, 2] i
      ≤ ![Psup, Wsup] i * nu := by
    intro i
    fin_cases i
    · simpa using weight_plus nu j hnu
    · simpa using weight_pm nu j (by omega) (max_le hjn hj) (by rw [abs_neg, abs_one]) hW
  rw [split_M3 _ _ _ _ (by omega : 2 ≤ j), Cg_plus, zero_mul, zero_add]
  convert tail_plus' nu j p hnu hj hjn _ _ hC hρ using 2
  simp only [Fin.sum_univ_two, Matrix.cons_val_zero, Matrix.cons_val_one]
  ring

/-! ## Controls: false statements proved false -/

/-- `split_sums` needs j ≥ 2: at j = 1 (c = 0, u = v = z = 1) its left side is 1/4 and its right side 3/8, since the
i = 2 term of the first sum and the term z_{j−2} do not exist there. -/
theorem control_j1 : ¬ ∀ (c : ℂ) (w lr : ℝ) (u v z : ℕ → ℂ) (j : ℕ), 1 ≤ j →
    c * ∑ i ∈ Icc 1 j, lapG u v i * ((2 * ((j - i : ℕ) : ℂ) + 1 + lr * w * I) * z (j - i))
        + ∑ i ∈ Icc 1 (j + 1), lapG u v i * z (j + 1 - i)
      = bI c w lr u v z j
        + c * (u 0 * v 0 / 8) * ((2 * ((j - 1 : ℕ) : ℂ) + 1 + lr * w * I) * z (j - 1))
        + c * ((u 0 * v 1 + u 1 * v 0) / 16) * ((2 * ((j - 2 : ℕ) : ℂ) + 1 + lr * w * I) * z (j - 2))
        + u 0 * v 0 / 8 * z j + (u 0 * v 1 + u 1 * v 0) / 16 * z (j - 1)
        + (u 0 * v j + u j * v 0) / (8 * ((j : ℂ) + 1)) * z 0 := by
  intro h
  have h1 := h 0 0 0 (fun _ => 1) (fun _ => 1) (fun _ => 1) 1 le_rfl
  rw [show Icc 1 (1 + 1) = {1, 2} by decide, sum_insert (by decide), sum_singleton, lapG_one, lapG_two] at h1
  simp only [bI, show Icc 3 1 = ∅ by decide, show Ioo 0 1 = ∅ by decide, sum_empty] at h1
  norm_num at h1

/-- `triple` needs its far-end terms: without them it fails at λ = ν = 0, d = 1, j = 2, where
far = −1/60 and ρ = 1. -/
theorem control_no_far : ¬ ∀ (w nu lp lq lr : ℝ) (dp dq dr : ℂ) (j : ℕ), 2 ≤ j →
    -(cj w nu j * ∑ i ∈ Icc 1 j, lapG (Xf dp w lp) (Xf dq w lq) i
          * ((2 * ((j - i : ℕ) : ℂ) + 1 + lr * w * I) * Xf dr w lr (j - i))
        + ∑ i ∈ Icc 1 (j + 1), lapG (Xf dp w lp) (Xf dq w lq) i * Xf dr w lr (j + 1 - i)) / T w nu (j + 1)
      = near w nu lp lq lr dp dq dr j * rho w lr nu j
        - bI (cj w nu j) w lr (Xf dp w lp) (Xf dq w lq) (Xf dr w lr) j / T w nu (j + 1) := by
  intro h
  have h1 := h 0 0 0 0 0 1 1 1 2 le_rfl
  rw [triple 0 0 0 0 0 1 1 1 le_rfl, rho_self] at h1
  have hf : far 0 0 1 1 1 ((2 : ℕ) : ℂ) = -1 / 60 := by
    simp only [far, r0, Route3Cancel.A, Route3Cancel.al, Route3Cancel.be]
    norm_num
  rw [hf] at h1
  have h2 : (1 : ℂ) / 30 = 0 := by linear_combination -h1
  norm_num at h2

/-- `adm_M3` needs the degree filter: keeping every product (`ok = fun _ => true`) admits the triple
(+1, +1, +1) of degree 0 at ν = μ = 3, which `trip` excludes. -/
theorem control_ok : ¬ ∀ (nu mu : ℝ) (p : ℂ) (a b c : Fin 3),
    (⟨lab mu, amp p, deg, fun _ => true⟩ : Inputs (Fin 3)).adm nu a b c ↔ (a, b, c) ∈ trip nu mu := by
  intro h
  have h1 := (h 3 3 0 0 0 0).1 ⟨rfl, by simp [lab]; norm_num⟩
  rw [mem_trip] at h1
  simp [deg] at h1

end

end DSS.Route3Split
