import DSS.Route3Cancel

/-!
# σ₁ by Darboux telescoping: the exact identities (proof/D_entire.md §6; FORMAL.md row 16; #1135)

D_entire.md §6 writes the order-3 coefficient of target 1 in closed form. With α = (1 + iω)/2, β = (2 + iω)/2, the
order-1 Kummer values are d̃¹_l = d₀ T_l, T_l = (α)_l (β)_l / l! = ∏_{m<l} a_m, a_m = (m + α)(m + β)/(m + 1), and
`exact_sigma.sequences` gives d̃³ by the first-order recursion d̃³_{j+1} = a_j d̃³_j − b_j, d̃³_0 = 0, with b_j built
from the g^{[ν]} convolutions. Here `T`, `d1`, `s1`, `g0`, `g2`, `Ss`, `Sd`, `bj`, `d3` transcribe `sequences`, `base` is
amp_flint's Γ(j + 1)/(Γ(α + j)Γ(β + j)) and `R` its normalised order-3 value with the de-mixing E₂ d̃¹⁻ and the ψ term.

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
7. `lim_symF`, `lim_symG`: j²F(j) → i(7 − ω² − 2iω)/8 and, for ω ≠ 0, j²G(j) → i(7 − ω² + 5iω)/16 (§6.4), from
   F and G over their five linear factors (`symF_x`, `symG_x`; the numerators are `symFG.py`'s).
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
    + 2 * I * (6 * w ^ 3 + 19 * I * w ^ 2 - 28 * w - 2 * I) * x ^ 2 - w * (w + I) * (w + 2 * I) * (2 * w + 3 * I) * x ^ 3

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

end

end DSS.DarbouxSigma
