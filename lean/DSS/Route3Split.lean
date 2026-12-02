import DSS.Route3Interior
import DSS.Route3Cancel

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

end

end DSS.Route3Split
