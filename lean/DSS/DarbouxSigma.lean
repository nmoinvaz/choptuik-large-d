import DSS.Route3Cancel

/-!
# σ₁ by Darboux telescoping: the exact identities (proof/D_entire.md §6; FORMAL.md row 16; #1135)

D_entire.md §6 writes the order-3 coefficient of target 1 in closed form. With α = (1 + iω)/2, β = (2 + iω)/2, the
order-1 Kummer values are d̃¹_l = d₀ T_l, T_l = (α)_l (β)_l / l! = ∏_{m<l} a_m, a_m = (m + α)(m + β)/(m + 1), and
`exact_sigma.sequences` gives d̃³ by the first-order recursion d̃³_{j+1} = a_j d̃³_j − b_j, d̃³_0 = 0, with b_j built
from the g^{[ν]} convolutions. Here `T`, `d1`, `s1`, `g0`, `g2`, `Ss`, `Sd`, `bj`, `d3` transcribe `sequences`, `base`
is amp_flint's Γ(j + 1)/(Γ(α + j)Γ(β + j)) and `R` its normalised order-3 value with the de-mixing E₂ d̃¹⁻ and the
ψ term.

What is proved:

1. `base_mul_T`: base_j T_j = K = 1/(Γ(α)Γ(β)) for every j (Mathlib's Γ(z + n)/Γ(z) = (z)_n), and `T_eq_poch`;
2. `darboux`, `d3_eq`: the Darboux solution d̃³_j = −T_j Σ_{i<j} b_i/T_{i+1} of any first-order recursion of this
   form, and so of `d3`;
3. `R_div_K`, `dR`: R_j/K and ΔR_j/K = −b_j/T_{j+1} + E₂d₀⁻(ρ_{j+1} − ρ_j) + h₂d₀(1/(α + j) + 1/(β + j)), with
   ρ_j = T⁻_j/T_j (Mathlib's ψ(z + 1) = ψ(z) + 1/z);
4. `norm_rho`, `A_sub`, `rho_step`: |ρ_j| = 1 for real ω, a⁻_j − a_j = −iω(2j + 3/2)/(j + 1) and
   ρ_{j+1} − ρ_j = φ(j)ρ_j, φ(j) = −iω(2j + 3/2)/((j + α)(j + β));
5. `split`: for j ≥ 2, ΔR_j/K = F(j) + ρ_j G(j) − r_j/T_{j+1} exactly, where F and G are `Route3Cancel.symF`,
   `symG` (`exact_sigma._sym_tail`) and r_j (`rest`) is the explicit sum of the terms of b_j they leave out: i ≥ 3 of
   both convolutions and the interior of g_{j+1}'s convolution (`bj_split`, `sel_eq`);
6. `cancel_exact`: with row 19's `cancel_nat`, j(ΔR_j/K + r_j/T_{j+1}) → 0 for ω ≠ 0, so the O(1/j) cancellation of
   P6_route3.md §2 holds for the exact increment, not only for `tail()`'s model of it;
7. `lim_symF`, `lim_symG`: j²F(j) → i(7 − ω² − 2iω)/8 and, for ω ≠ 0, j²G(j) → i(7 − ω² + 5iω)/16 (§6.2), from
   F and G over their five linear factors (`symF_x`, `symG_x`; the numerators are `symFG.py`'s);
8. `r_sq`, `r_ge`, `r_le`: r_m = |a_m| has r_m² = ((m + 1/2)² + ω²/4)((m + 1)² + ω²/4)/(m + 1)², so
   m + 1/2 ≤ r_m ≤ m + 1 + ω²/(4(m + 1)) for every real ω (§6.3);
9. `r_mono`, `r_mono'`: r_m is increasing for m ≥ 1 when ω² ≤ 20, for every m, which covers ω/ω∞ ∈ [0.99, 1.01]
   (ω² ≈ 14.9 at 1.01 ω∞); §6.3 checks m ≤ ⌊ω²/2⌋ + 2 in arb and uses r_m ≤ m + 1 + ω²/(4(m + 1)) beyond;
10. `t_logconv`, `t_prod_anti`, `t_prod_le_ends`: for t_l = |T_l| and ω² ≤ 20, t_l t_{n−l} decreases from the ends
   toward the middle, so t_l t_{n−l} ≤ t_1 t_{n−1} on 1 ≤ l ≤ n − 1; `t_ratio`: t_{j−k} ∏_{q=0}^{k}(j − q + 1/2) ≤
   t_{j+1} for k ≤ j and every real ω;
11. `sbp`, `sbp_G`, `Q_tendsto`, `sbp_G_tail`: §6.4's summation by parts, Σ_{i≤n} ρ_{J+i}G_{J+i} = ρ_{J+n+1}Q_{J+n}
   − ρ_J Q_J + Σ_{i<n} ρ_{J+i+1}(Q_{J+i} − Q_{J+i+1}) with Q = G/φ, and for ω ≠ 0 Q_j → 0, so the boundary term
   vanishes as n → ∞.

The controls (false statements proved false) show that r_m is not increasing from m = 0 (`control_mono_m0`, ω = 4),
that the bound on ω is needed (`control_mono_w`, ω = 6), that log-convexity fails at l = 0 (`control_logconv_l0`),
that m + 1/2 cannot be raised to m + 1 (`control_r_ge_one`), and that the two limits reject a changed constant
(`control_lim_symF`, `control_lim_symG`).

Not proved here (FORMAL.md row 16, part B): the bound on |g^{[ν]}_i|, the j⁻³ bound on r_j/T_{j+1} with C₃, the
bound C₂ on the summation-by-parts remainder, and the F sum by partial fractions (these need enclosures of ψ and the
Hurwitz ζ). The numerical enclosure of σ₁ stays outside Lean.
-/

namespace DSS.DarbouxSigma

open Complex Filter Topology Finset DSS.Route3Cancel

noncomputable section

/-- A complex number with positive real part is not 0, −1, −2, …. -/
theorem ne_neg_nat {z : ℂ} (h : 0 < z.re) (m : ℕ) : z ≠ -(m : ℂ) := by
  intro e
  have hm : (0 : ℝ) ≤ m := Nat.cast_nonneg m
  rw [e] at h
  simp only [neg_re, natCast_re] at h
  linarith

/-- l + c ≠ 0 for l ∈ ℕ and Re c > 0. -/
theorem nat_add_ne {c : ℂ} (h : 0 < c.re) (l : ℕ) : (l : ℂ) + c ≠ 0 := by
  intro e
  have hl : (0 : ℝ) ≤ l := Nat.cast_nonneg l
  have := congrArg re e
  simp only [add_re, natCast_re, zero_re] at this
  linarith

/-- a^λ_l ≠ 0 for every l ∈ ℕ. -/
theorem A_ne (w lam : ℝ) (l : ℕ) : A w lam l ≠ 0 := by
  have h1 := nat_add_ne (c := al w lam) (by simp) l
  have h2 := nat_add_ne (c := be w lam) (by simp) l
  have h3 := nat_add_ne (c := 1) (by simp) l
  simp only [A]
  exact div_ne_zero (mul_ne_zero h1 h2) h3

/-- T^λ_l = ∏_{m<l} a^λ_m (`exact_sigma.sequences`' `Tp`, `Tm`). -/
def T (w lam : ℝ) : ℕ → ℂ
  | 0 => 1
  | l + 1 => T w lam l * A w lam l

theorem T_zero (w lam : ℝ) : T w lam 0 = 1 := rfl

theorem T_succ (w lam : ℝ) (l : ℕ) : T w lam (l + 1) = T w lam l * A w lam l := rfl

theorem T_ne (w lam : ℝ) (l : ℕ) : T w lam l ≠ 0 := by
  induction l with
  | zero => simp [T]
  | succ n ih => rw [T_succ]; exact mul_ne_zero ih (A_ne w lam n)

/-- T^λ_j = (α_λ)_j (β_λ)_j / j!. -/
theorem T_eq_poch (w lam : ℝ) (j : ℕ) :
    T w lam j = (ascPochhammer ℂ j).eval (al w lam) * (ascPochhammer ℂ j).eval (be w lam) / (j.factorial : ℂ) := by
  induction j with
  | zero => simp [T]
  | succ n ih =>
    have h1 : ((n : ℂ) + 1) ≠ 0 := nat_add_ne (c := 1) (by simp) n
    have hf : (n.factorial : ℂ) ≠ 0 := by exact_mod_cast n.factorial_ne_zero
    rw [T_succ, ih, ascPochhammer_succ_eval, ascPochhammer_succ_eval, Nat.factorial_succ]
    simp only [A]
    push_cast
    field_simp
    ring

/-- base_j = Γ(j+1)/(Γ(α+j)Γ(β+j)) (amp_flint_par.py, `AmpPar` rows). -/
def base (w : ℝ) (j : ℕ) : ℂ := Gamma ((j : ℂ) + 1) / (Gamma (al w 1 + j) * Gamma (be w 1 + j))

/-- K = 1/(Γ(α)Γ(β)). -/
def K (w : ℝ) : ℂ := (Gamma (al w 1) * Gamma (be w 1))⁻¹

theorem K_ne (w : ℝ) : K w ≠ 0 :=
  inv_ne_zero (mul_ne_zero (Gamma_ne_zero_of_re_pos (by simp)) (Gamma_ne_zero_of_re_pos (by simp)))

/-- **base_j T_j = K** for every j. -/
theorem base_mul_T (w : ℝ) (j : ℕ) : base w j * T w 1 j = K w := by
  have ha := Gamma_add_nat_div_Gamma_eq (n := j) (al w 1) (fun k => ne_neg_nat (by simp) k)
  have hb := Gamma_add_nat_div_Gamma_eq (n := j) (be w 1) (fun k => ne_neg_nat (by simp) k)
  have ga : Gamma (al w 1) ≠ 0 := Gamma_ne_zero_of_re_pos (by simp)
  have gb : Gamma (be w 1) ≠ 0 := Gamma_ne_zero_of_re_pos (by simp)
  have gaj : Gamma (al w 1 + j) ≠ 0 := Gamma_ne_zero_of_re_pos (by simp; positivity)
  have gbj : Gamma (be w 1 + j) ≠ 0 := Gamma_ne_zero_of_re_pos (by simp; positivity)
  have hf : (j.factorial : ℂ) ≠ 0 := by exact_mod_cast j.factorial_ne_zero
  rw [div_eq_iff ga] at ha
  rw [div_eq_iff gb] at hb
  have pa : (ascPochhammer ℂ j).eval (al w 1) ≠ 0 := fun e => gaj (by rw [ha, e, zero_mul])
  have pb : (ascPochhammer ℂ j).eval (be w 1) ≠ 0 := fun e => gbj (by rw [hb, e, zero_mul])
  rw [base, K, T_eq_poch, Gamma_nat_eq_factorial, ha, hb]
  field_simp

/-- **Darboux.** The solution of d_{j+1} = α_j d_j − b_j with d_0 = 0 is d_j = −t_j Σ_{i<j} b_i/t_{i+1}, where
t_{j+1} = α_j t_j and every t_j ≠ 0. -/
theorem darboux {t al b d : ℕ → ℂ} (ht : ∀ j, t (j + 1) = al j * t j) (hne : ∀ j, t j ≠ 0)
    (hd0 : d 0 = 0) (hd : ∀ j, d (j + 1) = al j * d j - b j) (j : ℕ) :
    d j = -t j * ∑ i ∈ range j, b i / t (i + 1) := by
  induction j with
  | zero => simp [hd0]
  | succ n ih =>
    have h := hne (n + 1)
    rw [hd, ih, sum_range_succ]
    field_simp
    rw [ht]
    ring

/-- d₀^λ = −iλ: −i for harmonic +1, i for −1. -/
def dz (lam : ℝ) : ℂ := -I * lam

/-- Order 1: d̃¹_l[λ] = d₀^λ T^λ_l. -/
def d1 (w lam : ℝ) (l : ℕ) : ℂ := dz lam * T w lam l

/-- s̃¹_l[λ] = (2l + 1 + iλω) d̃¹_l[λ]. -/
def s1 (w lam : ℝ) (l : ℕ) : ℂ := (2 * l + 1 + I * lam * w) * d1 w lam l

/-- g^{[0]}_m = (1/(8m)) Σ_{i<m} (d̃¹_i[+] d̃¹_{m−1−i}[−] + d̃¹_i[−] d̃¹_{m−1−i}[+]). -/
def g0 (w : ℝ) (m : ℕ) : ℂ :=
  (∑ i ∈ range m, (d1 w 1 i * d1 w (-1) (m - 1 - i) + d1 w (-1) i * d1 w 1 (m - 1 - i))) / (8 * m)

/-- g^{[2]}_m = (1/(8m)) Σ_{i<m} d̃¹_i[+] d̃¹_{m−1−i}[+]. -/
def g2 (w : ℝ) (m : ℕ) : ℂ := (∑ i ∈ range m, d1 w 1 i * d1 w 1 (m - 1 - i)) / (8 * m)

/-- 𝒮^s_j = Σ_{i=1}^{j} (g^{[0]}_i s̃¹_{j−i}[+] + g^{[2]}_i s̃¹_{j−i}[−]) (channels (0, +1), (2, −1)). -/
def Ss (w : ℝ) (j : ℕ) : ℂ := ∑ i ∈ Icc 1 j, (g0 w i * s1 w 1 (j - i) + g2 w i * s1 w (-1) (j - i))

/-- 𝒮^d_n = Σ_{i=1}^{n} (g^{[0]}_i d̃¹_{n−i}[+] + g^{[2]}_i d̃¹_{n−i}[−]). -/
def Sd (w : ℝ) (n : ℕ) : ℂ := ∑ i ∈ Icc 1 n, (g0 w i * d1 w 1 (n - i) + g2 w i * d1 w (-1) (n - i))

/-- b_j = c_j 𝒮^s_j + 𝒮^d_{j+1}. -/
def bj (w : ℝ) (j : ℕ) : ℂ := cj w 1 j * Ss w j + Sd w (j + 1)

/-- Order 3 by the two s-steps of `exact_sigma.sequences`: d̃³_0 = 0 and
d̃³_{j+1} = (2j + 2 + iω)((2j + 1 + iω) d̃³_j − 𝒮^s_j)/(4(j + 1)) − 𝒮^d_{j+1}. -/
def d3 (w : ℝ) : ℕ → ℂ
  | 0 => 0
  | j + 1 => (2 * j + 2 + I * w) * ((2 * j + 1 + I * w) * d3 w j - Ss w j) / (4 * (j + 1)) - Sd w (j + 1)

/-- The two s-steps are one first-order step: d̃³_{j+1} = a_j d̃³_j − b_j. -/
theorem d3_succ (w : ℝ) (j : ℕ) : d3 w (j + 1) = A w 1 j * d3 w j - bj w j := by
  have h1 : ((j : ℂ) + 1) ≠ 0 := nat_add_ne (c := 1) (by simp) j
  simp only [d3, bj, cj, A, al, be]
  push_cast
  field_simp
  ring

/-- **The Darboux form of order 3:** d̃³_j = −T_j Σ_{i<j} b_i/T_{i+1}. -/
theorem d3_eq (w : ℝ) (j : ℕ) : d3 w j = -T w 1 j * ∑ i ∈ range j, bj w i / T w 1 (i + 1) :=
  darboux (al := fun j => A w 1 j) (fun j => by rw [T_succ, mul_comm]) (T_ne w 1) rfl (d3_succ w) j

/-- E₂ = 1/(8iω), the de-mixing constant. -/
def E2 (w : ℝ) : ℂ := 1 / (8 * I * w)

/-- R_j = base_j (d̃³_j + E₂ d̃¹_j[−]) + h₂ (ψ(α + j) + ψ(β + j)) d₀ K, h₂ = 1/4 (`AmpPar._ys` at order 3). -/
def R (w : ℝ) (j : ℕ) : ℂ :=
  base w j * (d3 w j + E2 w * d1 w (-1) j) + 1 / 4 * (digamma (al w 1 + j) + digamma (be w 1 + j)) * dz 1 * K w

/-- ρ_j = T⁻_j/T_j. -/
def rho (w : ℝ) (j : ℕ) : ℂ := T w (-1) j / T w 1 j

/-- base_j = K/T_j. -/
theorem base_eq (w : ℝ) (j : ℕ) : base w j = K w / T w 1 j := by
  rw [eq_div_iff (T_ne w 1 j), base_mul_T]

/-- **R_j/K = −Σ_{i<j} b_i/T_{i+1} + E₂d₀⁻ρ_j + h₂d₀(ψ(α + j) + ψ(β + j)).** -/
theorem R_div_K (w : ℝ) (j : ℕ) :
    R w j / K w = -∑ i ∈ range j, bj w i / T w 1 (i + 1) + E2 w * dz (-1) * rho w j
      + 1 / 4 * dz 1 * (digamma (al w 1 + j) + digamma (be w 1 + j)) := by
  have hK := K_ne w
  have hT := T_ne w 1 j
  rw [R, base_eq, d3_eq, rho, d1]
  field_simp

/-- **The increment:** ΔR_j/K = −b_j/T_{j+1} + E₂d₀⁻(ρ_{j+1} − ρ_j) + h₂d₀(1/(α + j) + 1/(β + j)). -/
theorem dR (w : ℝ) (j : ℕ) :
    (R w (j + 1) - R w j) / K w = -(bj w j / T w 1 (j + 1)) + E2 w * dz (-1) * (rho w (j + 1) - rho w j)
      + 1 / 4 * dz 1 * ((al w 1 + j)⁻¹ + (be w 1 + j)⁻¹) := by
  have ha := digamma_apply_add_one (al w 1 + j) (ne_neg_nat (by simp; positivity))
  have hb := digamma_apply_add_one (be w 1 + j) (ne_neg_nat (by simp; positivity))
  rw [sub_div, R_div_K, R_div_K, sum_range_succ]
  push_cast
  rw [← add_assoc, ← add_assoc, ha, hb]
  ring

/-- ρ_{j+1} = ρ_j a⁻_j/a_j. -/
theorem rho_succ (w : ℝ) (j : ℕ) : rho w (j + 1) = rho w j * (A w (-1) j / A w 1 j) := by
  have h1 := T_ne w 1 j
  have h2 := A_ne w 1 j
  simp only [rho, T_succ]
  field_simp

/-- a⁻_j − a_j = −iω(2j + 3/2)/(j + 1). -/
theorem A_sub (w : ℝ) (J : ℂ) (hJ : J + 1 ≠ 0) : A w (-1) J - A w 1 J = -I * w * (2 * J + 3 / 2) / (J + 1) := by
  simp only [A, al, be]
  push_cast
  field_simp
  ring

/-- **ρ_{j+1} − ρ_j = φ(j) ρ_j** with φ(j) = −iω(2j + 3/2)/((j + α)(j + β)). -/
theorem rho_step (w : ℝ) (j : ℕ) :
    rho w (j + 1) - rho w j = -I * w * (2 * j + 3 / 2) / ((j + al w 1) * (j + be w 1)) * rho w j := by
  have h1 : ((j : ℂ) + 1) ≠ 0 := nat_add_ne (c := 1) (by simp) j
  have ha : ((j : ℂ) + al w 1) ≠ 0 := nat_add_ne (by simp) j
  have hb : ((j : ℂ) + be w 1) ≠ 0 := nat_add_ne (by simp) j
  rw [rho_succ, show rho w j * (A w (-1) j / A w 1 j) - rho w j = rho w j * ((A w (-1) j - A w 1 j) / A w 1 j) by
    have := A_ne w 1 j; field_simp, A_sub w j h1]
  simp only [A]
  field_simp

/-- α₋ = conj α₊, β₋ = conj β₊ for real ω. -/
theorem A_conj (w : ℝ) (l : ℕ) : A w (-1) l = (starRingEnd ℂ) (A w 1 l) := by
  simp only [A, al, be, map_div₀, map_mul, map_add, map_natCast, map_one, map_ofNat, conj_I, conj_ofReal]
  push_cast
  ring

/-- T⁻_j = conj T_j. -/
theorem T_conj (w : ℝ) (j : ℕ) : T w (-1) j = (starRingEnd ℂ) (T w 1 j) := by
  induction j with
  | zero => simp [T]
  | succ n ih => rw [T_succ, T_succ, ih, A_conj, map_mul]

/-- **|ρ_j| = 1** for real ω. -/
theorem norm_rho (w : ℝ) (j : ℕ) : ‖rho w j‖ = 1 := by
  rw [rho, norm_div, T_conj, norm_conj]
  exact div_self (norm_ne_zero_iff.mpr (T_ne w 1 j))

/-- The terms of b_j that F and G collect (`exact_sigma._sym_tail`): i = 1 and i = 2 of both convolutions, and of
𝒮^d_{j+1}'s term i = j + 1 the l = 0 and l = j terms of g_{j+1}'s convolution. -/
def sel (w : ℝ) (j : ℕ) : ℂ :=
  cj w 1 j * (g0 w 1 * s1 w 1 (j - 1) + g2 w 1 * s1 w (-1) (j - 1))
    + (g0 w 1 * d1 w 1 j + g2 w 1 * d1 w (-1) j)
    + cj w 1 j * (g0 w 2 * s1 w 1 (j - 2) + g2 w 2 * s1 w (-1) (j - 2))
    + (g0 w 2 * d1 w 1 (j - 1) + g2 w 2 * d1 w (-1) (j - 1))
    + ((d1 w 1 0 * d1 w (-1) j + d1 w (-1) 0 * d1 w 1 j) + (d1 w 1 j * d1 w (-1) 0 + d1 w (-1) j * d1 w 1 0))
        / (8 * (j + 1)) * d1 w 1 0
    + (d1 w 1 0 * d1 w 1 j + d1 w 1 j * d1 w 1 0) / (8 * (j + 1)) * d1 w (-1) 0

/-- The terms of b_j that F and G leave out: i ≥ 3 of both convolutions (i ≤ j), and the interior 0 < l < j of
g_{j+1}'s convolution in 𝒮^d_{j+1}'s term i = j + 1. -/
def rest (w : ℝ) (j : ℕ) : ℂ :=
  cj w 1 j * ∑ i ∈ Icc 3 j, (g0 w i * s1 w 1 (j - i) + g2 w i * s1 w (-1) (j - i))
    + ∑ i ∈ Icc 3 j, (g0 w i * d1 w 1 (j + 1 - i) + g2 w i * d1 w (-1) (j + 1 - i))
    + (∑ l ∈ Ioo 0 j, (d1 w 1 l * d1 w (-1) (j - l) + d1 w (-1) l * d1 w 1 (j - l))) / (8 * (j + 1)) * d1 w 1 0
    + (∑ l ∈ Ioo 0 j, d1 w 1 l * d1 w 1 (j - l)) / (8 * (j + 1)) * d1 w (-1) 0

theorem Icc_one {j : ℕ} (hj : 2 ≤ j) : Icc 1 j = insert 1 (insert 2 (Icc 3 j)) := by
  ext i; simp; omega

theorem Icc_one_succ {j : ℕ} (hj : 2 ≤ j) : Icc 1 (j + 1) = insert 1 (insert 2 (insert (j + 1) (Icc 3 j))) := by
  ext i; simp; omega

theorem range_ends {j : ℕ} (hj : 1 ≤ j) : range (j + 1) = insert 0 (insert j (Ioo 0 j)) := by
  ext i; simp; omega

/-- **b_j = (the terms F and G collect) + (the rest)**, for j ≥ 2. -/
theorem bj_split (w : ℝ) {j : ℕ} (hj : 2 ≤ j) : bj w j = sel w j + rest w j := by
  have hg0 : g0 w (j + 1) = ((d1 w 1 0 * d1 w (-1) j + d1 w (-1) 0 * d1 w 1 j)
      + ((d1 w 1 j * d1 w (-1) 0 + d1 w (-1) j * d1 w 1 0)
      + ∑ l ∈ Ioo 0 j, (d1 w 1 l * d1 w (-1) (j - l) + d1 w (-1) l * d1 w 1 (j - l)))) / (8 * (j + 1)) := by
    rw [g0, range_ends (by omega), sum_insert (by simp; omega), sum_insert (by simp)]
    have e : ∀ l, j + 1 - 1 - l = j - l := fun l => by omega
    simp only [e, Nat.sub_zero, Nat.sub_self]
    push_cast
    ring
  have hg2 : g2 w (j + 1) = ((d1 w 1 0 * d1 w 1 j) + ((d1 w 1 j * d1 w 1 0)
      + ∑ l ∈ Ioo 0 j, d1 w 1 l * d1 w 1 (j - l))) / (8 * (j + 1)) := by
    rw [g2, range_ends (by omega), sum_insert (by simp; omega), sum_insert (by simp)]
    have e : ∀ l, j + 1 - 1 - l = j - l := fun l => by omega
    simp only [e, Nat.sub_zero, Nat.sub_self]
    push_cast
    ring
  rw [bj, Ss, Sd, Icc_one hj, Icc_one_succ hj, sum_insert (by simp), sum_insert (by simp),
    sum_insert (by simp; omega), sum_insert (by simp; omega), sum_insert (by simp), Nat.sub_self, hg0, hg2,
    show j + 1 - 1 = j by omega, show j + 1 - 2 = j - 1 by omega, sel, rest]
  ring

/-- T_{j+2} in terms of T_j. -/
theorem T_add2 (w lam : ℝ) (n : ℕ) : T w lam (n + 2) = T w lam n * A w lam n * A w lam (n + 1) := by
  rw [show n + 2 = (n + 1) + 1 from rfl, T_succ, T_succ]
  push_cast
  ring

/-- T_{j+3} in terms of T_j. -/
theorem T_add3 (w lam : ℝ) (n : ℕ) :
    T w lam (n + 3) = T w lam n * A w lam n * A w lam (n + 1) * A w lam (n + 2) := by
  rw [show n + 3 = (n + 2) + 1 from rfl, T_succ, T_add2]
  push_cast
  ring

theorem g0_one (w : ℝ) : g0 w 1 = (d1 w 1 0 * d1 w (-1) 0 + d1 w (-1) 0 * d1 w 1 0) / 8 := by
  simp [g0]

theorem g0_two (w : ℝ) : g0 w 2 = ((d1 w 1 0 * d1 w (-1) 1 + d1 w (-1) 0 * d1 w 1 1)
    + (d1 w 1 1 * d1 w (-1) 0 + d1 w (-1) 1 * d1 w 1 0)) / 16 := by
  simp only [g0, sum_range_succ, sum_range_zero]
  norm_num

theorem g2_one (w : ℝ) : g2 w 1 = d1 w 1 0 * d1 w 1 0 / 8 := by
  simp [g2]

theorem g2_two (w : ℝ) : g2 w 2 = (d1 w 1 0 * d1 w 1 1 + d1 w 1 1 * d1 w 1 0) / 16 := by
  simp only [g2, sum_range_succ, sum_range_zero]
  norm_num

/-- **The h1 tail is F + ρG.** The collected terms over T_{j+1}, the de-mixing and the ψ normalisation add up to
`_sym_tail`'s F(j) + ρ_j G(j) (`Route3Cancel.symF`, `symG`), identically in ω, for j ≥ 2. -/
theorem sel_eq (w : ℝ) {j : ℕ} (hj : 2 ≤ j) :
    -(sel w j / T w 1 (j + 1)) + E2 w * dz (-1) * (rho w (j + 1) - rho w j)
      + 1 / 4 * dz 1 * ((al w 1 + j)⁻¹ + (be w 1 + j)⁻¹) = symF w j + rho w j * symG w j := by
  obtain ⟨n, rfl⟩ : ∃ n, j = n + 2 := ⟨j - 2, by omega⟩
  have hX := T_ne w 1 n
  have hY := T_ne w (-1) n
  have q0 := A_ne w 1 0
  have q1 := A_ne w (-1) 0
  have p0 := A_ne w 1 n
  have p1 := A_ne w 1 (n + 1)
  have p2 := A_ne w 1 (n + 2)
  have m0 := A_ne w (-1) n
  have m1 := A_ne w (-1) (n + 1)
  have m2 := A_ne w (-1) (n + 2)
  have ha := nat_add_ne (c := al w 1) (by simp) (n + 2)
  have hb := nat_add_ne (c := be w 1) (by simp) (n + 2)
  have h3 : (n : ℂ) + 2 + 1 ≠ 0 := by exact_mod_cast Nat.succ_ne_zero (n + 2)
  push_cast at q0 q1 p1 p2 m1 m2 ha hb
  simp only [sel, show n + 2 - 1 = n + 1 by omega, show n + 2 - 2 = n by omega, g0_one, g0_two, g2_one, g2_two,
    rho, d1, s1, dz, symF, symG, cj, T_succ, T_zero]
  push_cast
  rw [show (n : ℂ) + 2 - 1 = n + 1 by ring, show (n : ℂ) + 2 - 2 = n by ring,
    show (1 : ℂ) / (8 * I * w) = E2 w from rfl]
  simp only [al, be, ofReal_one, mul_one, one_mul] at ha hb ⊢
  field_simp
  ring

/-- **The exact increment is F + ρG minus the left-out terms**: for j ≥ 2,
(R_{j+1} − R_j)/K = F(j) + ρ_j G(j) − r_j/T_{j+1}, with r_j = `rest w j`. -/
theorem split (w : ℝ) {j : ℕ} (hj : 2 ≤ j) :
    (R w (j + 1) - R w j) / K w = symF w j + rho w j * symG w j - rest w j / T w 1 (j + 1) := by
  rw [dR, bj_split w hj, ← sel_eq w hj, add_div]
  ring

/-- **Row 19's cancellation holds for the exact increment**: j((R_{j+1} − R_j)/K + r_j/T_{j+1}) → 0, i.e. the
collected part F + ρG of the exact increment is o(1/j), for ω ≠ 0. -/
theorem cancel_exact (w : ℝ) (hw : w ≠ 0) :
    Tendsto (fun j : ℕ => (j : ℂ) * ((R w (j + 1) - R w j) / K w + rest w j / T w 1 (j + 1))) atTop (𝓝 0) := by
  have hF := bg.cancel_nat w 1 hw 1
  have hG := bg.cancel_nat w 1 hw (-1)
  simp only [h1_symF, h1_symG] at hF hG
  have hG' : Tendsto (fun j : ℕ => rho w j * ((j : ℂ) * symG w j)) atTop (𝓝 0) := by
    rw [tendsto_zero_iff_norm_tendsto_zero] at hG ⊢
    simpa only [norm_mul, norm_rho, one_mul] using hG
  have h := hF.add hG'
  rw [add_zero] at h
  refine h.congr' ?_
  filter_upwards [eventually_ge_atTop 2] with j hj
  rw [split w hj]
  ring


/-- x³ times F's numerator at J = 1/x (the J³, J², J, 1 coefficients, `symFG.py`). -/
def NFx (w x : ℝ) : ℂ :=
  -8 * (w ^ 2 + 2 * I * w - 7) - 4 * I * (w ^ 3 + 6 * I * w ^ 2 - 21 * w - 15 * I) * x
    + 2 * I * (6 * w ^ 3 + 19 * I * w ^ 2 - 28 * w - 2 * I) * x ^ 2
    - w * (w + I) * (w + 2 * I) * (2 * w + 3 * I) * x ^ 3

/-- x⁵ times F's denominator 2(−2iJ + ω)(−2iJ + ω − 2i)(−2iJ + ω − i)(−2iJ + ω + i)(−2iJ + ω + 2i) at J = 1/x. -/
def DFx (w x : ℝ) : ℂ :=
  2 * (-2 * I + w * x) * (-2 * I + (w - 2 * I) * x) * (-2 * I + (w - I) * x) * (-2 * I + (w + I) * x)
    * (-2 * I + (w + 2 * I) * x)

/-- x³ times G's numerator at J = 1/x (the J³, J², J, 1 coefficients of `symFG.py`). -/
def NGx (w x : ℝ) : ℂ :=
  8 * (w ^ 2 - 5 * I * w - 7) - 4 * (w - I) * (4 * w - 15 * I) * x + 2 * (7 * w ^ 2 - 12 * I * w - 2) * x ^ 2
    - 3 * I * w * (w - 2 * I) * (w - I) * x ^ 3

/-- x⁵ times G's denominator 4(2iJ + ω)(−2iJ + ω − 2i)(−2iJ + ω − i)(2iJ + ω − 2i)(2iJ + ω − i) at J = 1/x. -/
def DGx (w x : ℝ) : ℂ :=
  4 * (2 * I + w * x) * (-2 * I + (w - 2 * I) * x) * (-2 * I + (w - I) * x) * (2 * I + (w - 2 * I) * x)
    * (2 * I + (w - I) * x)

/-- Every factor of DFx has imaginary part below 0 for 0 ≤ x < 1. -/
theorem DFx_ne (w : ℝ) {x : ℝ} (h0 : 0 ≤ x) (h1 : x < 1) : DFx w x ≠ 0 := by
  simp only [DFx]
  refine mul_ne_zero (mul_ne_zero (mul_ne_zero (mul_ne_zero (mul_ne_zero two_ne_zero ?_) ?_) ?_) ?_) ?_ <;>
    intro e <;> have := congrArg im e <;> simp at this <;> linarith

/-- The factors of DGx have imaginary parts ±2 + O(x), nonzero for 0 ≤ x < 1. -/
theorem DGx_ne (w : ℝ) {x : ℝ} (h0 : 0 ≤ x) (h1 : x < 1) : DGx w x ≠ 0 := by
  simp only [DGx]
  refine mul_ne_zero (mul_ne_zero (mul_ne_zero (mul_ne_zero (mul_ne_zero (by norm_num) ?_) ?_) ?_) ?_) ?_ <;>
    intro e <;> have := congrArg im e <;> simp at this <;> linarith

/-- Powers of i up to 12, for `ring_nf` normal forms. -/
theorem I_pows : I ^ 2 = -1 ∧ I ^ 3 = -I ∧ I ^ 4 = 1 ∧ I ^ 5 = I ∧ I ^ 6 = -1 ∧ I ^ 7 = -I ∧ I ^ 8 = 1 ∧ I ^ 9 = I ∧
    I ^ 10 = -1 ∧ I ^ 11 = -I ∧ I ^ 12 = 1 := by
  have h4 : I ^ 4 = 1 := I_pow_four
  have h8 : I ^ 8 = 1 := by rw [show (8 : ℕ) = 4 * 2 from rfl, pow_mul, h4, one_pow]
  have h12 : I ^ 12 = 1 := by rw [show (12 : ℕ) = 4 * 3 from rfl, pow_mul, h4, one_pow]
  refine ⟨I_sq, ?_, h4, ?_, ?_, ?_, h8, ?_, ?_, ?_, h12⟩
  · rw [pow_succ, I_sq]; ring
  · rw [pow_succ, h4, one_mul]
  · rw [show (6 : ℕ) = 4 + 2 from rfl, pow_add, h4, I_sq, one_mul]
  · rw [show (7 : ℕ) = 4 + 2 + 1 from rfl, pow_add, pow_add, h4, I_sq]; ring
  · rw [pow_succ, h8, one_mul]
  · rw [show (10 : ℕ) = 8 + 2 from rfl, pow_add, h8, I_sq, one_mul]
  · rw [show (11 : ℕ) = 8 + 2 + 1 from rfl, pow_add, pow_add, h8, I_sq]; ring

set_option maxHeartbeats 800000 in
set_option maxRecDepth 20000 in
/-- j²F(j) DFx(1/j) = NFx(1/j) for j ≥ 2: F over its five linear factors. -/
theorem symF_x (w : ℝ) (n : ℕ) :
    ((n + 2 : ℕ) : ℂ) ^ 2 * symF w (n + 2 : ℕ) * DFx w (1 / (n + 2 : ℕ)) = NFx w (1 / (n + 2 : ℕ)) := by
  have a0 := nat_add_ne (c := al w 1) (by norm_num) n
  have a1 := nat_add_ne (c := al w 1) (by norm_num) (n + 1)
  have a2 := nat_add_ne (c := al w 1) (by norm_num) (n + 2)
  have b0 := nat_add_ne (c := be w 1) (by norm_num) n
  have b1 := nat_add_ne (c := be w 1) (by norm_num) (n + 1)
  have b2 := nat_add_ne (c := be w 1) (by norm_num) (n + 2)
  have h7 : (n : ℂ) + 1 ≠ 0 := by exact_mod_cast Nat.succ_ne_zero n
  have h8 : (n : ℂ) + 2 ≠ 0 := by exact_mod_cast Nat.succ_ne_zero (n + 1)
  have h9 : (n : ℂ) + 2 + 1 ≠ 0 := by exact_mod_cast Nat.succ_ne_zero (n + 2)
  push_cast at a1 a2 b1 b2
  have ea : ((1 : ℂ) + I * w) / 2 = al w 1 := by simp [al]
  have eb : ((2 : ℂ) + I * w) / 2 = be w 1 := by simp [be]
  simp only [symF, NFx, DFx, A]
  push_cast
  rw [show (n : ℂ) + 2 - 1 = n + 1 by ring, show (n : ℂ) + 2 - 2 = n by ring, ea, eb]
  field_simp
  simp only [al, be, ofReal_one, ofReal_neg, mul_one, mul_neg]
  ring_nf
  obtain ⟨i2, i3, i4, i5, i6, i7, i8, i9, i10, i11, i12⟩ := I_pows
  simp only [i2, i3, i4, i5, i6, i7, i8, i9, i10, i11, i12]
  ring_nf


set_option maxHeartbeats 800000 in
set_option maxRecDepth 20000 in
/-- j²G(j) DGx(1/j) = NGx(1/j) for j ≥ 2 and ω ≠ 0. -/
theorem symG_x (w : ℝ) (hw : w ≠ 0) (n : ℕ) :
    ((n + 2 : ℕ) : ℂ) ^ 2 * symG w (n + 2 : ℕ) * DGx w (1 / (n + 2 : ℕ)) = NGx w (1 / (n + 2 : ℕ)) := by
  have a0 := nat_add_ne (c := al w 1) (by norm_num) n
  have a1 := nat_add_ne (c := al w 1) (by norm_num) (n + 1)
  have a2 := nat_add_ne (c := al w 1) (by norm_num) (n + 2)
  have b0 := nat_add_ne (c := be w 1) (by norm_num) n
  have b1 := nat_add_ne (c := be w 1) (by norm_num) (n + 1)
  have b2 := nat_add_ne (c := be w 1) (by norm_num) (n + 2)
  have c0 := nat_add_ne (c := al w (-1)) (by norm_num) n
  have c1 := nat_add_ne (c := al w (-1)) (by norm_num) (n + 1)
  have c2 := nat_add_ne (c := al w (-1)) (by norm_num) (n + 2)
  have d0 := nat_add_ne (c := be w (-1)) (by norm_num) n
  have d1 := nat_add_ne (c := be w (-1)) (by norm_num) (n + 1)
  have d2 := nat_add_ne (c := be w (-1)) (by norm_num) (n + 2)
  have h7 : (n : ℂ) + 1 ≠ 0 := by exact_mod_cast Nat.succ_ne_zero n
  have h8 : (n : ℂ) + 2 ≠ 0 := by exact_mod_cast Nat.succ_ne_zero (n + 1)
  have h9 : (n : ℂ) + 2 + 1 ≠ 0 := by exact_mod_cast Nat.succ_ne_zero (n + 2)
  have hw' : (w : ℂ) ≠ 0 := ofReal_ne_zero.mpr hw
  push_cast at a1 a2 b1 b2 c1 c2 d1 d2
  simp only [symG, NGx, DGx, A]
  push_cast
  rw [show (n : ℂ) + 2 - 1 = n + 1 by ring, show (n : ℂ) + 2 - 2 = n by ring]
  field_simp
  simp only [al, be, ofReal_one, ofReal_neg, mul_one, mul_neg]
  ring_nf
  obtain ⟨i2, i3, i4, i5, i6, i7, i8, i9, i10, i11, i12⟩ := I_pows
  simp only [i2, i3, i4, i5, i6, i7, i8, i9, i10, i11, i12]
  ring_nf

/-- 1/(n + 2) < 1. -/
theorem x_lt (n : ℕ) : 1 / ((n + 2 : ℕ) : ℝ) < 1 := by
  rw [div_lt_one (by positivity)]
  push_cast
  linarith [(Nat.cast_nonneg n : (0 : ℝ) ≤ n)]

/-- 1/(n + 2) → 0. -/
theorem x_tendsto : Tendsto (fun n : ℕ => 1 / ((n + 2 : ℕ) : ℝ)) atTop (𝓝 0) :=
  tendsto_one_div_atTop_nhds_zero_nat.comp (tendsto_add_atTop_nat 2)

/-- **j²F(j) → i(7 − ω² − 2iω)/8.** -/
theorem lim_symF (w : ℝ) :
    Tendsto (fun j : ℕ => (j : ℂ) ^ 2 * symF w j) atTop (𝓝 (I * (7 - w ^ 2 - 2 * I * w) / 8)) := by
  have hc : ContinuousAt (fun x : ℝ => NFx w x / DFx w x) 0 :=
    ((by unfold NFx; fun_prop : Continuous (NFx w)).continuousAt).div
      ((by unfold DFx; fun_prop : Continuous (DFx w)).continuousAt) (DFx_ne w le_rfl one_pos)
  have h := hc.tendsto.comp x_tendsto
  have e0 : NFx w 0 / DFx w 0 = I * (7 - w ^ 2 - 2 * I * w) / 8 := by
    have := DFx_ne w le_rfl one_pos
    rw [div_eq_iff this]
    simp only [NFx, DFx, ofReal_zero, mul_zero, add_zero, sub_zero, zero_pow two_ne_zero, zero_pow three_ne_zero]
    ring_nf
    rw [I_pows.2.2.2.2.2.1]
    ring_nf
    rw [I_pows.2.2.2.2.1]
    ring
  rw [e0] at h
  rw [← tendsto_add_atTop_iff_nat 2]
  refine h.congr' (Eventually.of_forall fun n => ?_)
  simp only [Function.comp_apply]
  rw [div_eq_iff (DFx_ne w (by positivity) (x_lt n)), ← symF_x w n]

/-- **j²G(j) → i(7 − ω² + 5iω)/16** for ω ≠ 0. -/
theorem lim_symG (w : ℝ) (hw : w ≠ 0) :
    Tendsto (fun j : ℕ => (j : ℂ) ^ 2 * symG w j) atTop (𝓝 (I * (7 - w ^ 2 + 5 * I * w) / 16)) := by
  have hc : ContinuousAt (fun x : ℝ => NGx w x / DGx w x) 0 :=
    ((by unfold NGx; fun_prop : Continuous (NGx w)).continuousAt).div
      ((by unfold DGx; fun_prop : Continuous (DGx w)).continuousAt) (DGx_ne w le_rfl one_pos)
  have h := hc.tendsto.comp x_tendsto
  have e0 : NGx w 0 / DGx w 0 = I * (7 - w ^ 2 + 5 * I * w) / 16 := by
    have := DGx_ne w le_rfl one_pos
    rw [div_eq_iff this]
    simp only [NGx, DGx, ofReal_zero, mul_zero, add_zero, sub_zero, zero_pow two_ne_zero, zero_pow three_ne_zero]
    ring_nf
    rw [I_pows.2.2.2.2.2.1]
    ring_nf
    rw [I_pows.2.2.2.2.1]
    ring
  rw [e0] at h
  rw [← tendsto_add_atTop_iff_nat 2]
  refine h.congr' (Eventually.of_forall fun n => ?_)
  simp only [Function.comp_apply]
  rw [div_eq_iff (DGx_ne w (by positivity) (x_lt n)), ← symG_x w hw n]

/-- r_m = |a_m|. -/
def r (w : ℝ) (m : ℕ) : ℝ := ‖A w 1 m‖

/-- t_l = |T_l|. -/
def t (w : ℝ) (l : ℕ) : ℝ := ‖T w 1 l‖

theorem t_succ (w : ℝ) (l : ℕ) : t w (l + 1) = t w l * r w l := by
  rw [t, t, r, T_succ, norm_mul]

theorem t_pos (w : ℝ) (l : ℕ) : 0 < t w l := norm_pos_iff.mpr (T_ne w 1 l)

/-- r_m² = ((m + 1/2)² + ω²/4)((m + 1)² + ω²/4)/(m + 1)². -/
theorem r_sq (w : ℝ) (m : ℕ) :
    r w m ^ 2 = ((m + 1 / 2) ^ 2 + w ^ 2 / 4) * ((m + 1) ^ 2 + w ^ 2 / 4) / (m + 1) ^ 2 := by
  have h1 : (m : ℝ) + 1 ≠ 0 := by positivity
  rw [r, A, norm_div, norm_mul, div_pow, mul_pow, Complex.sq_norm, Complex.sq_norm, Complex.sq_norm]
  simp [normSq_apply, al, be]
  ring

theorem r_nonneg (w : ℝ) (m : ℕ) : 0 ≤ r w m := norm_nonneg _

/-- **m + 1/2 ≤ r_m.** -/
theorem r_ge (w : ℝ) (m : ℕ) : (m : ℝ) + 1 / 2 ≤ r w m := by
  have h1 : (0 : ℝ) < (m : ℝ) + 1 := by positivity
  have h := r_sq w m
  have hle : ((m : ℝ) + 1 / 2) ^ 2 ≤ r w m ^ 2 := by
    rw [h, le_div_iff₀ (by positivity)]
    nlinarith [sq_nonneg (w : ℝ), sq_nonneg ((m : ℝ) + 1 / 2)]
  nlinarith [r_nonneg w m]

/-- **r_m ≤ m + 1 + ω²/(4(m + 1)).** -/
theorem r_le (w : ℝ) (m : ℕ) : r w m ≤ (m : ℝ) + 1 + w ^ 2 / (4 * (m + 1)) := by
  have h1 : (0 : ℝ) < (m : ℝ) + 1 := by positivity
  have hR : (m : ℝ) + 1 + w ^ 2 / (4 * (m + 1)) = ((m + 1) ^ 2 + w ^ 2 / 4) / (m + 1) := by
    field_simp
  have h0 : 0 ≤ (m : ℝ) + 1 + w ^ 2 / (4 * (m + 1)) := by positivity
  have hle : r w m ^ 2 ≤ ((m : ℝ) + 1 + w ^ 2 / (4 * (m + 1))) ^ 2 := by
    rw [r_sq, hR, div_pow, div_le_div_iff_of_pos_right (by positivity)]
    have : ((m : ℝ) + 1 / 2) ^ 2 ≤ (m + 1) ^ 2 := by nlinarith
    have hu : 0 ≤ ((m : ℝ) + 1) ^ 2 + w ^ 2 / 4 := by positivity
    nlinarith
  exact (pow_le_pow_iff_left₀ (r_nonneg w m) h0 two_ne_zero).mp hle

/-- **r_m is increasing for m ≥ 1 when ω² ≤ 20** (§6.3; this covers ω/ω∞ ∈ [0.99, 1.01]). With k = m − 1 and
u = ω²/4, (m + 1)² r²_{m+1}·(…) − (m + 2)² r²_m·(…) is 2k⁵ + 24k⁴ + 114k³ + (u + 268)k² + k((5 − u)(2u + 11/2) + 569/2)
+ (5 − u)(5u + 81/4) + 171/4, a sum of nonnegative terms. -/
theorem r_mono (w : ℝ) (hw : w ^ 2 ≤ 20) {m : ℕ} (hm : 1 ≤ m) : r w m ≤ r w (m + 1) := by
  have hk : (0 : ℝ) ≤ (m : ℝ) - 1 := by
    have : (1 : ℝ) ≤ m := by exact_mod_cast hm
    linarith
  have hu0 : 0 ≤ w ^ 2 / 4 := by positivity
  have h5 : 0 ≤ 5 - w ^ 2 / 4 := by linarith
  have e : (((m + 1 + 1 / 2) ^ 2 + w ^ 2 / 4) * ((m + 1 + 1) ^ 2 + w ^ 2 / 4)) * ((m : ℝ) + 1) ^ 2
      - (((m + 1 / 2) ^ 2 + w ^ 2 / 4) * ((m + 1) ^ 2 + w ^ 2 / 4)) * ((m : ℝ) + 1 + 1) ^ 2
      = 2 * (m - 1) ^ 5 + 24 * (m - 1) ^ 4 + 114 * (m - 1) ^ 3 + (w ^ 2 / 4 + 268) * (m - 1) ^ 2
        + (m - 1) * ((5 - w ^ 2 / 4) * (2 * (w ^ 2 / 4) + 11 / 2) + 569 / 2)
        + ((5 - w ^ 2 / 4) * (5 * (w ^ 2 / 4) + 81 / 4) + 171 / 4) := by ring
  have p1 := pow_nonneg hk 5
  have p2 := pow_nonneg hk 4
  have p3 := pow_nonneg hk 3
  have p4 := mul_nonneg (by positivity : (0 : ℝ) ≤ w ^ 2 / 4 + 268) (pow_nonneg hk 2)
  have p5 := mul_nonneg hk (add_nonneg (mul_nonneg h5 (by positivity : (0 : ℝ) ≤ 2 * (w ^ 2 / 4) + 11 / 2))
    (by norm_num : (0 : ℝ) ≤ 569 / 2))
  have p6 := add_nonneg (mul_nonneg h5 (by positivity : (0 : ℝ) ≤ 5 * (w ^ 2 / 4) + 81 / 4))
    (by norm_num : (0 : ℝ) ≤ 171 / 4)
  have hsq : r w m ^ 2 ≤ r w (m + 1) ^ 2 := by
    rw [r_sq, r_sq, div_le_div_iff₀ (by positivity) (by positivity)]
    push_cast
    nlinarith
  exact (pow_le_pow_iff_left₀ (r_nonneg w m) (r_nonneg w (m + 1)) two_ne_zero).mp hsq

/-- r_a ≤ r_b for 1 ≤ a ≤ b, ω² ≤ 20. -/
theorem r_mono' (w : ℝ) (hw : w ^ 2 ≤ 20) {a b : ℕ} (ha : 1 ≤ a) (hab : a ≤ b) : r w a ≤ r w b := by
  induction b, hab using Nat.le_induction with
  | base => exact le_rfl
  | succ n hn ih => exact ih.trans (r_mono w hw (ha.trans hn))

/-- **Log-convexity:** for 1 ≤ l and 2l + 1 ≤ n, t_{l+1} t_{n−l−1} ≤ t_l t_{n−l} (ω² ≤ 20). -/
theorem t_logconv (w : ℝ) (hw : w ^ 2 ≤ 20) {l n : ℕ} (hl : 1 ≤ l) (hln : 2 * l + 1 ≤ n) :
    t w (l + 1) * t w (n - (l + 1)) ≤ t w l * t w (n - l) := by
  have hr := r_mono' w hw hl (show l ≤ n - (l + 1) by omega)
  have hp := mul_pos (t_pos w l) (t_pos w (n - (l + 1)))
  rw [show n - l = n - (l + 1) + 1 by omega, t_succ, t_succ]
  nlinarith

/-- **t_l t_{n−l} decreases toward the middle:** for 1 ≤ l ≤ l' and 2l' ≤ n, t_{l'} t_{n−l'} ≤ t_l t_{n−l}. -/
theorem t_prod_anti (w : ℝ) (hw : w ^ 2 ≤ 20) {l l' n : ℕ} (hl : 1 ≤ l) (hll : l ≤ l') (hn : 2 * l' ≤ n) :
    t w l' * t w (n - l') ≤ t w l * t w (n - l) := by
  induction l', hll using Nat.le_induction with
  | base => exact le_rfl
  | succ k hk ih => exact (t_logconv w hw (hl.trans hk) (by omega)).trans (ih (by omega))

/-- **The ends dominate:** for 1 ≤ l ≤ n − 1, t_l t_{n−l} ≤ t_1 t_{n−1} (ω² ≤ 20). -/
theorem t_prod_le_ends (w : ℝ) (hw : w ^ 2 ≤ 20) {l n : ℕ} (hl : 1 ≤ l) (hln : l + 1 ≤ n) :
    t w l * t w (n - l) ≤ t w 1 * t w (n - 1) := by
  rcases le_or_gt (2 * l) n with h | h
  · exact t_prod_anti w hw le_rfl hl h
  · have := t_prod_anti w hw (l := 1) (l' := n - l) (n := n) le_rfl (by omega) (by omega)
    rwa [show n - (n - l) = l by omega, mul_comm (t w (n - l))] at this

/-- **The ratio bound** of §6.3: t_{j−k} ∏_{q=0}^{k} (j − q + 1/2) ≤ t_{j+1} for k ≤ j, from r_m ≥ m + 1/2. -/
theorem t_ratio (w : ℝ) {j k : ℕ} (hk : k ≤ j) :
    t w (j - k) * ∏ q ∈ range (k + 1), ((j : ℝ) - q + 1 / 2) ≤ t w (j + 1) := by
  induction k with
  | zero =>
    simp only [Nat.sub_zero, zero_add, prod_range_one, Nat.cast_zero, sub_zero]
    rw [t_succ]
    exact mul_le_mul_of_nonneg_left (r_ge w j) (t_pos w j).le
  | succ k ih =>
    have hP : 0 ≤ ∏ q ∈ range (k + 1), ((j : ℝ) - q + 1 / 2) := by
      refine prod_nonneg fun q hq => ?_
      have : (q : ℝ) ≤ j := by exact_mod_cast (by simp at hq; omega : q ≤ j)
      linarith
    have hs : t w (j - (k + 1)) * ((j : ℝ) - ↑(k + 1) + 1 / 2) ≤ t w (j - k) := by
      rw [show j - k = j - (k + 1) + 1 by omega, t_succ]
      refine mul_le_mul_of_nonneg_left ?_ (t_pos w _).le
      have := r_ge w (j - (k + 1))
      rwa [Nat.cast_sub (by omega : k + 1 ≤ j)] at this
    rw [prod_range_succ]
    calc t w (j - (k + 1)) * ((∏ q ∈ range (k + 1), ((j : ℝ) - q + 1 / 2)) * ((j : ℝ) - ↑(k + 1) + 1 / 2))
        = (t w (j - (k + 1)) * ((j : ℝ) - ↑(k + 1) + 1 / 2)) * ∏ q ∈ range (k + 1), ((j : ℝ) - q + 1 / 2) := by
          ring
      _ ≤ t w (j - k) * ∏ q ∈ range (k + 1), ((j : ℝ) - q + 1 / 2) := mul_le_mul_of_nonneg_right hs hP
      _ ≤ t w (j + 1) := ih (by omega)

/-- **Summation by parts** (§6.4): if ρ_{j+1} − ρ_j = φ_j ρ_j and G_j = φ_j Q_j, then
Σ_{i=0}^{n} ρ_{J+i} G_{J+i} = ρ_{J+n+1} Q_{J+n} − ρ_J Q_J + Σ_{i<n} ρ_{J+i+1}(Q_{J+i} − Q_{J+i+1}). -/
theorem sbp {ρ φ Q G : ℕ → ℂ} (hρ : ∀ j, ρ (j + 1) - ρ j = φ j * ρ j) (hG : ∀ j, G j = φ j * Q j) (J n : ℕ) :
    ∑ i ∈ range (n + 1), ρ (J + i) * G (J + i)
      = ρ (J + n + 1) * Q (J + n) - ρ J * Q J + ∑ i ∈ range n, ρ (J + i + 1) * (Q (J + i) - Q (J + i + 1)) := by
  induction n with
  | zero =>
    simp only [zero_add, sum_range_one, add_zero, sum_range_zero, hG]
    linear_combination (-Q J) * hρ J
  | succ n ih =>
    rw [sum_range_succ, ih, sum_range_succ, hG, ← add_assoc]
    linear_combination (-Q (J + n + 1)) * hρ (J + n + 1)

/-- φ_j = −iω(2j + 3/2)/((j + α)(j + β)), the step of ρ. -/
def phi (w : ℝ) (j : ℕ) : ℂ := -I * w * (2 * j + 3 / 2) / ((j + al w 1) * (j + be w 1))

theorem phi_ne (w : ℝ) (hw : w ≠ 0) (j : ℕ) : phi w j ≠ 0 := by
  have ha : ((j : ℂ) + al w 1) ≠ 0 := nat_add_ne (by simp) j
  have hb : ((j : ℂ) + be w 1) ≠ 0 := nat_add_ne (by simp) j
  have h2 : (2 : ℂ) * j + 3 / 2 ≠ 0 := by
    have h : (0 : ℝ) < 2 * j + 3 / 2 := by positivity
    intro e
    have := congrArg re e
    simp at this
    linarith
  simp only [phi]
  exact div_ne_zero (mul_ne_zero (mul_ne_zero (neg_ne_zero.mpr I_ne_zero) (ofReal_ne_zero.mpr hw)) h2)
    (mul_ne_zero ha hb)

/-- Q_j = G_j/φ_j. -/
def Q (w : ℝ) (j : ℕ) : ℂ := symG w j / phi w j

/-- **§6.4's summation by parts for the G sum:** Σ_{i=0}^{n} ρ_{J+i} G_{J+i} = ρ_{J+n+1} Q_{J+n} − ρ_J Q_J
+ Σ_{i<n} ρ_{J+i+1}(Q_{J+i} − Q_{J+i+1}) for ω ≠ 0. -/
theorem sbp_G (w : ℝ) (hw : w ≠ 0) (J n : ℕ) :
    ∑ i ∈ range (n + 1), rho w (J + i) * symG w ((J + i : ℕ) : ℂ)
      = rho w (J + n + 1) * Q w (J + n) - rho w J * Q w J
        + ∑ i ∈ range n, rho w (J + i + 1) * (Q w (J + i) - Q w (J + i + 1)) :=
  sbp (φ := phi w) (G := fun j : ℕ => symG w (j : ℂ)) (Q := Q w) (fun j => by rw [rho_step, phi])
    (fun j => by rw [Q, mul_div_cancel₀ _ (phi_ne w hw j)]) J n

/-- jφ_j in x = 1/j. -/
def phix (w x : ℝ) : ℂ := -I * w * (2 + 3 / 2 * x) / ((1 + al w 1 * x) * (1 + be w 1 * x))

theorem one_add_ne {c : ℂ} (hc : 0 ≤ c.re) {x : ℝ} (hx : 0 ≤ x) : 1 + c * x ≠ 0 := by
  intro e
  have := congrArg re e
  simp at this
  nlinarith

theorem phix_eq (w : ℝ) (n : ℕ) : ((n + 2 : ℕ) : ℂ) * phi w (n + 2 : ℕ) = phix w (1 / (n + 2 : ℕ)) := by
  have ha : ((n : ℂ) + 2 + al w 1) ≠ 0 := by
    have := nat_add_ne (c := al w 1) (by simp) (n + 2); push_cast at this; exact this
  have hb : ((n : ℂ) + 2 + be w 1) ≠ 0 := by
    have := nat_add_ne (c := be w 1) (by simp) (n + 2); push_cast at this; exact this
  have h2 : (n : ℂ) + 2 ≠ 0 := by exact_mod_cast Nat.succ_ne_zero (n + 1)
  simp only [phi, phix]
  push_cast
  field_simp

/-- **Q_j → 0** for ω ≠ 0 (jφ_j → −2iω and j²G_j converges), so the boundary term of `sbp_G` vanishes. -/
theorem Q_tendsto (w : ℝ) (hw : w ≠ 0) : Tendsto (Q w) atTop (𝓝 0) := by
  have hφ : Tendsto (fun n : ℕ => ((n + 2 : ℕ) : ℂ) * phi w (n + 2 : ℕ)) atTop (𝓝 (-2 * I * w)) := by
    have hc : ContinuousAt (phix w) 0 := by
      refine ContinuousAt.div (by fun_prop) (by fun_prop) ?_
      exact mul_ne_zero (one_add_ne (by simp) le_rfl) (one_add_ne (by simp) le_rfl)
    have h := hc.tendsto.comp x_tendsto
    rw [show phix w 0 = -2 * I * w by simp [phix]; ring] at h
    exact h.congr fun n => (phix_eq w n).symm
  have hG := (lim_symG w hw).comp (tendsto_add_atTop_nat 2)
  have hne : (-2 * I * w : ℂ) ≠ 0 := by simp [hw]
  have hjQ := hG.div hφ hne
  have hx : Tendsto (fun n : ℕ => ((1 / (n + 2 : ℕ) : ℝ) : ℂ)) atTop (𝓝 0) := by
    have := (continuous_ofReal.tendsto 0).comp x_tendsto
    rw [ofReal_zero] at this
    exact this
  have h := hjQ.mul hx
  rw [mul_zero] at h
  rw [← tendsto_add_atTop_iff_nat 2]
  refine h.congr fun n => ?_
  have h2 : ((n + 2 : ℕ) : ℂ) ≠ 0 := by exact_mod_cast Nat.succ_ne_zero (n + 1)
  have hp := phi_ne w hw (n + 2)
  simp only [Pi.div_apply, Function.comp_apply, Q]
  push_cast at h2 ⊢
  field_simp

/-- **§6.4's identity with the boundary term gone:** Σ_{i≤n} ρ_{J+i}G_{J+i} − (−ρ_J Q_J
+ Σ_{i<n} ρ_{J+i+1}(Q_{J+i} − Q_{J+i+1})) → 0 as n → ∞, for ω ≠ 0. -/
theorem sbp_G_tail (w : ℝ) (hw : w ≠ 0) (J : ℕ) :
    Tendsto (fun n => ∑ i ∈ range (n + 1), rho w (J + i) * symG w ((J + i : ℕ) : ℂ)
      - (-(rho w J * Q w J) + ∑ i ∈ range n, rho w (J + i + 1) * (Q w (J + i) - Q w (J + i + 1)))) atTop (𝓝 0) := by
  have hQ : Tendsto (fun n => Q w (J + n)) atTop (𝓝 0) :=
    (Q_tendsto w hw).comp (tendsto_atTop_mono (fun n => Nat.le_add_left n J) tendsto_id)
  have h : Tendsto (fun n => rho w (J + n + 1) * Q w (J + n)) atTop (𝓝 0) := by
    rw [tendsto_zero_iff_norm_tendsto_zero] at hQ ⊢
    simpa only [norm_mul, norm_rho, one_mul] using hQ
  refine h.congr fun n => ?_
  rw [sbp_G w hw]
  ring

/-- Control: r_m is not increasing from m = 0 (§6.3: r₀ > r₁ at ω∞). At ω = 4, r₀² = 85/4 > r₁² = 25/2. -/
theorem control_mono_m0 : ¬ ∀ w : ℝ, w ^ 2 ≤ 20 → r w 0 ≤ r w 1 := by
  intro h
  have h2 := mul_self_le_mul_self (r_nonneg 4 0) (h 4 (by norm_num))
  rw [← sq, ← sq, r_sq, r_sq] at h2
  norm_num at h2

/-- Control: monotonicity needs a bound on ω. At ω = 6, r₁² = 585/16 > r₂² = 61/2. -/
theorem control_mono_w : ¬ ∀ w : ℝ, r w 1 ≤ r w 2 := by
  intro h
  have h2 := mul_self_le_mul_self (r_nonneg 6 1) (h 6)
  rw [← sq, ← sq, r_sq, r_sq] at h2
  norm_num at h2

/-- Control: log-convexity fails at l = 0. At ω = 4, n = 2: t₁t₁ = r₀² > t₀t₂ = r₀r₁. -/
theorem control_logconv_l0 : ¬ ∀ w : ℝ, w ^ 2 ≤ 20 → t w 1 * t w 1 ≤ t w 0 * t w 2 := by
  intro h
  have h1 := h 4 (by norm_num)
  have e2 : t 4 2 = t 4 1 * r 4 1 := t_succ 4 1
  have e1 : t 4 1 = t 4 0 * r 4 0 := t_succ 4 0
  have h0 : t 4 0 = 1 := by simp [t, T_zero]
  rw [e2, e1, h0, one_mul, one_mul] at h1
  have hr : 0 < r 4 0 := by have := r_ge 4 0; push_cast at this; linarith
  have h3 := mul_self_le_mul_self (r_nonneg 4 0) (le_of_mul_le_mul_left h1 hr)
  rw [← sq, ← sq, r_sq, r_sq] at h3
  norm_num at h3

/-- Control: the 1/2 in r_m ≥ m + 1/2 cannot be raised to 1. At ω = 0, r₀ = 1/2. -/
theorem control_r_ge_one : ¬ ∀ (w : ℝ) (m : ℕ), (m : ℝ) + 1 ≤ r w m := by
  intro h
  have h2 := mul_self_le_mul_self (by norm_num) (h 0 0)
  rw [← sq, ← sq, r_sq] at h2
  norm_num at h2

/-- Control: the limit of j²F with the sign of its iω term flipped is false at ω = 1 (limits are unique). -/
theorem control_lim_symF : ¬ ∀ w : ℝ,
    Tendsto (fun j : ℕ => (j : ℂ) ^ 2 * symF w j) atTop (𝓝 (I * (7 - w ^ 2 + 2 * I * w) / 8)) := by
  intro h
  have e := congrArg re (tendsto_nhds_unique (h 1) (lim_symF 1))
  simp at e
  norm_num at e

/-- Control: the limit of j²G with the factor 1/16 read as 1/8 is false at ω = 1. -/
theorem control_lim_symG : ¬ ∀ w : ℝ, w ≠ 0 →
    Tendsto (fun j : ℕ => (j : ℂ) ^ 2 * symG w j) atTop (𝓝 (I * (7 - w ^ 2 + 5 * I * w) / 8)) := by
  intro h
  have e := congrArg re (tendsto_nhds_unique (h 1 one_ne_zero) (lim_symG 1 one_ne_zero))
  simp at e
  norm_num at e

end

end DSS.DarbouxSigma
