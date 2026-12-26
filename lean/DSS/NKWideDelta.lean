import DSS.NKWideColumn

/-!
# `δG` of a column in the exponential weights, and the multipliers of `A` and `B` (proof/A_all.md §3 "High harmonics"; row 82; #1329)

* `dn j ν ω = √((2j+1)² + (νω)²)` is `|2j+1+iνω|`: `norm_a` (`‖(1+e(2j+1))/(2j+1+iνω)‖ = 1/dn + e(2j+1)/dn`) and `norm_b`
  (`‖2(j+1)/(2j+2+iνω)‖ = (2j+2)/dnB`).
* `ab_le`: `A` and `B` together, `1/√(t²+a²) · (t+1)/√((t+1)²+a²) ≤ 1/(2a) + 1/a²` (the note's "`(t+1)/(t²+a²) ≤ 1/(2a) + 1/a²`").
* `deltaG_eq`: `δG = G·Id + c B(W·Id + c k₁)`, `Id = ½∫d′`.
* `delta_bd`: in a centred weight with the norms of the fields, `Bd (vW r σ μ₀) (op K) δG`, `op = c²/r + d₀(cW + rG)/2` (the program's `op`),
  and the bounds of the two parts `G·Id` (`A` alone) and `c B(M)`, `M = W·Id + c k₁`.
-/

set_option linter.unusedSectionVars false

namespace DSS.NKWideDelta

open DSS.NKAlgebra DSS.NKHigh DSS.NKWide DSS.NKWideColumn Filter Topology

variable {ρ : ℝ} [Fact (0 < ρ)]

/-- `|2j+1+iνω|`. -/
noncomputable def dn (j : ℕ) (ν : ℤ) (ω : ℝ) : ℝ := Real.sqrt ((2 * (j : ℝ) + 1) ^ 2 + ((ν : ℝ) * ω) ^ 2)

/-- `|2j+2+iνω|`. -/
noncomputable def dnB (j : ℕ) (ν : ℤ) (ω : ℝ) : ℝ := Real.sqrt ((2 * (j : ℝ) + 2) ^ 2 + ((ν : ℝ) * ω) ^ 2)

theorem dn_pos (j : ℕ) (ν : ℤ) (ω : ℝ) : 0 < dn j ν ω := by
  unfold dn
  apply Real.sqrt_pos.2
  have : (0 : ℝ) < (2 * (j : ℝ) + 1) ^ 2 := by positivity
  nlinarith [sq_nonneg ((ν : ℝ) * ω)]

theorem dnB_pos (j : ℕ) (ν : ℤ) (ω : ℝ) : 0 < dnB j ν ω := by
  unfold dnB
  apply Real.sqrt_pos.2
  have : (0 : ℝ) < (2 * (j : ℝ) + 2) ^ 2 := by positivity
  nlinarith [sq_nonneg ((ν : ℝ) * ω)]

theorem norm_den (j : ℕ) (ν : ℤ) (ω : ℝ) : ‖((2 * j + 1 : ℂ) + Complex.I * ν * (ω : ℂ))‖ = dn j ν ω := by
  have : ((2 * j + 1 : ℂ) + Complex.I * ν * (ω : ℂ)) = (((2 * (j : ℝ) + 1 : ℝ)) : ℂ) + (((ν : ℝ) * ω : ℝ) : ℂ) * Complex.I := by
    push_cast; ring
  rw [this, Complex.norm_add_mul_I]; rfl

theorem norm_denB (j : ℕ) (ν : ℤ) (ω : ℝ) : ‖((2 * (j + 1) : ℂ) + Complex.I * ν * (ω : ℂ))‖ = dnB j ν ω := by
  have : ((2 * (j + 1) : ℂ) + Complex.I * ν * (ω : ℂ)) = (((2 * (j : ℝ) + 2 : ℝ)) : ℂ) + (((ν : ℝ) * ω : ℝ) : ℂ) * Complex.I := by
    push_cast; ring
  rw [this, Complex.norm_add_mul_I]; rfl

/-- **The multiplier of `A_e`**: `|(1+e(2j+1))/(2j+1+iνω)| = 1/dn + e(2j+1)/dn`. -/
theorem norm_a {e : ℝ} (he : 0 ≤ e) (j : ℕ) (ν : ℤ) (ω : ℝ) :
    ‖(1 + (e : ℂ) * (2 * j + 1)) / ((2 * j + 1 : ℂ) + Complex.I * ν * (ω : ℂ))‖ =
      1 / dn j ν ω + e * ((2 * (j : ℝ) + 1) / dn j ν ω) := by
  rw [norm_div, norm_den]
  have : ‖(1 + (e : ℂ) * (2 * j + 1))‖ = 1 + e * (2 * (j : ℝ) + 1) := by
    have : (1 + (e : ℂ) * (2 * j + 1)) = ((1 + e * (2 * (j : ℝ) + 1) : ℝ) : ℂ) := by push_cast; ring
    rw [this, Complex.norm_real, Real.norm_eq_abs, abs_of_nonneg (by positivity)]
  rw [this]; ring

/-- **The multiplier of `B`**: `|2(j+1)/(2j+2+iνω)| = (2j+2)/dnB`. -/
theorem norm_b (j : ℕ) (ν : ℤ) (ω : ℝ) :
    ‖(2 * (j + 1 : ℂ)) / ((2 * (j + 1) : ℂ) + Complex.I * ν * (ω : ℂ))‖ = (2 * (j : ℝ) + 2) / dnB j ν ω := by
  rw [norm_div, norm_denB]
  have : ‖(2 * (j + 1 : ℂ))‖ = 2 * (j : ℝ) + 2 := by
    have : (2 * (j + 1 : ℂ)) = ((2 * (j : ℝ) + 2 : ℝ) : ℂ) := by push_cast; ring
    rw [this, Complex.norm_real, Real.norm_eq_abs, abs_of_nonneg (by positivity)]
  rw [this]

theorem dn_ge_a {j : ℕ} {ν : ℤ} {ω a : ℝ} (ha : 0 ≤ a) (h : a ≤ |(ν : ℝ) * ω|) : Real.sqrt ((2 * (j : ℝ) + 1) ^ 2 + a ^ 2) ≤ dn j ν ω := by
  unfold dn
  apply Real.sqrt_le_sqrt
  have : a ^ 2 ≤ ((ν : ℝ) * ω) ^ 2 := by
    rw [← sq_abs ((ν : ℝ) * ω)]; exact pow_le_pow_left₀ ha h 2
  linarith

theorem dnB_ge_a {j : ℕ} {ν : ℤ} {ω a : ℝ} (ha : 0 ≤ a) (h : a ≤ |(ν : ℝ) * ω|) : Real.sqrt ((2 * (j : ℝ) + 2) ^ 2 + a ^ 2) ≤ dnB j ν ω := by
  unfold dnB
  apply Real.sqrt_le_sqrt
  have : a ^ 2 ≤ ((ν : ℝ) * ω) ^ 2 := by
    rw [← sq_abs ((ν : ℝ) * ω)]; exact pow_le_pow_left₀ ha h 2
  linarith

/-- `dn` grows with the power. -/
theorem dn_mono_j {j j' : ℕ} (h : j ≤ j') (ν : ℤ) (ω : ℝ) : dn j ν ω ≤ dn j' ν ω := by
  unfold dn
  apply Real.sqrt_le_sqrt
  have : (j : ℝ) ≤ j' := by exact_mod_cast h
  have h0 : (0 : ℝ) ≤ 2 * (j : ℝ) + 1 := by positivity
  nlinarith

/-- **`A` and `B` together** (the note: `(t+1)/(t²+a²) ≤ 1/(2a) + 1/a²`). -/
theorem ab_le {t a : ℝ} (ht : 0 ≤ t) (ha : 0 < a) :
    1 / Real.sqrt (t ^ 2 + a ^ 2) * ((t + 1) / Real.sqrt ((t + 1) ^ 2 + a ^ 2)) ≤ 1 / (2 * a) + 1 / a ^ 2 := by
  have h1 : 0 < t ^ 2 + a ^ 2 := by positivity
  have hs1 : 0 < Real.sqrt (t ^ 2 + a ^ 2) := Real.sqrt_pos.2 h1
  have hs2 : Real.sqrt (t ^ 2 + a ^ 2) ≤ Real.sqrt ((t + 1) ^ 2 + a ^ 2) :=
    Real.sqrt_le_sqrt (by nlinarith)
  have hs2' : 0 < Real.sqrt ((t + 1) ^ 2 + a ^ 2) := hs1.trans_le hs2
  have h2 : 1 / Real.sqrt (t ^ 2 + a ^ 2) * ((t + 1) / Real.sqrt ((t + 1) ^ 2 + a ^ 2)) ≤ (t + 1) / (t ^ 2 + a ^ 2) := by
    rw [one_div_mul_eq_div, div_div, div_le_div_iff₀ (by positivity) h1]
    have : (t ^ 2 + a ^ 2) = Real.sqrt (t ^ 2 + a ^ 2) * Real.sqrt (t ^ 2 + a ^ 2) := by
      rw [Real.mul_self_sqrt h1.le]
    have h3 : Real.sqrt (t ^ 2 + a ^ 2) * Real.sqrt (t ^ 2 + a ^ 2) ≤ Real.sqrt (t ^ 2 + a ^ 2) * Real.sqrt ((t + 1) ^ 2 + a ^ 2) :=
      mul_le_mul_of_nonneg_left hs2 hs1.le
    nlinarith [mul_nonneg (by linarith : (0 : ℝ) ≤ t + 1) (sub_nonneg.2 h3)]
  refine h2.trans ?_
  have h4 : t / (t ^ 2 + a ^ 2) ≤ 1 / (2 * a) := by
    rw [div_le_div_iff₀ h1 (by positivity)]
    nlinarith [sq_nonneg (t - a)]
  have h5 : 1 / (t ^ 2 + a ^ 2) ≤ 1 / a ^ 2 :=
    one_div_le_one_div_of_le (by positivity) (by nlinarith [sq_nonneg t])
  calc (t + 1) / (t ^ 2 + a ^ 2) = t / (t ^ 2 + a ^ 2) + 1 / (t ^ 2 + a ^ 2) := by ring
    _ ≤ _ := add_le_add h4 h5

section Delta

variable {r σ : ℝ} {μ₀ : ℤ}

/-- `Id = ½∫d′`. -/
noncomputable def Id' (d' : S ρ) : S ρ := (1 / 2 : ℂ) • integ ρ 0 d'

/-- The part of `δG` with `A` alone: `G · Id`. -/
noncomputable def T1of (ω : ℂ) (Y E d' : S ρ) : S ρ := Gof ρ ω Y E * Id' d'

/-- The middle function: `M = W · Id + c k₁`. -/
noncomputable def Mof (Y E k₁ d' : S ρ) : S ρ := Wof ρ Y E * Id' d' + cOf ρ E * k₁

/-- The part of `δG` with `A` and `B`: `c B(M)`. -/
noncomputable def T2of (ω : ℂ) (Y E k₁ d' : S ρ) : S ρ := cOf ρ E * Bop ρ 0 ω (Mof Y E k₁ d')

theorem deltaG_eq (ω : ℂ) (Y E k₁ d' : S ρ) : deltaG ω Y E k₁ d' = T1of ω Y E d' + T2of ω Y E k₁ d' := by
  unfold deltaG T1of T2of Mof Id' Gof Wof
  have : cOf ρ E * ((1 / 2 : ℂ) • integ ρ 0 d') * Y + cOf ρ E * k₁ =
      cOf ρ E * Y * ((1 / 2 : ℂ) • integ ρ 0 d') + cOf ρ E * k₁ := by ring
  rw [this]; ring

theorem bd_Id (hr : 0 < r) {D : ℝ} {d' : S ρ} (hd : Bd (vW r σ μ₀) D d') : Bd (vW r σ μ₀) (r * D / 2) (Id' d') :=
  bd_half (Bd.integ_vW hr hd)

theorem bd_T1 (hr : 0 < r) (hσ : 0 ≤ σ) {e : ℝ} {ω : ℂ} {Y E : S ρ} {cn Wn Gn y1 z1 r1 : ℝ}
    (hF : FieldBd r σ e ω Y E cn Wn Gn y1 z1 r1) {D : ℝ} {d' : S ρ} (hd : Bd (vW r σ μ₀) D d') :
    Bd (vW r σ μ₀) (Gn * (r * D / 2)) (T1of ω Y E d') :=
  Bd.mul1 (vW_nonneg hr.le σ μ₀) (vW_nonneg hr.le σ μ₀) (fun p q => vW_add hr.le hσ μ₀ p q) hF.G (bd_Id hr hd)

theorem bd_M (hr : 0 < r) (hσ : 0 ≤ σ) {e : ℝ} {ω : ℂ} {Y E : S ρ} {cn Wn Gn y1 z1 r1 : ℝ}
    (hF : FieldBd r σ e ω Y E cn Wn Gn y1 z1 r1) {K D : ℝ} {k₁ d' : S ρ} (hk : Bd (vW r σ μ₀) K k₁)
    (hd : Bd (vW r σ μ₀) D d') : Bd (vW r σ μ₀) (Wn * (r * D / 2) + cn * K) (Mof Y E k₁ d') := by
  have h1 := Bd.mul1 (vW_nonneg hr.le σ μ₀) (vW_nonneg hr.le σ μ₀) (fun p q => vW_add hr.le hσ μ₀ p q) hF.W (bd_Id hr hd)
  have h2 := Bd.mul1 (vW_nonneg hr.le σ μ₀) (vW_nonneg hr.le σ μ₀) (fun p q => vW_add hr.le hσ μ₀ p q) hF.c hk
  exact h1.add (vW_nonneg hr.le σ μ₀) h2

theorem bd_T2 (hr : 0 < r) (hσ : 0 ≤ σ) {e : ℝ} {ω : ℝ} (hω : ω ≠ 0) {Y E : S ρ} {cn Wn Gn y1 z1 r1 : ℝ}
    (hF : FieldBd r σ e (ω : ℂ) Y E cn Wn Gn y1 z1 r1) {K D : ℝ} {k₁ d' : S ρ} (hk : Bd (vW r σ μ₀) K k₁)
    (hd : Bd (vW r σ μ₀) D d') :
    Bd (vW r σ μ₀) (cn * (r⁻¹ * (Wn * (r * D / 2) + cn * K))) (T2of (ω : ℂ) Y E k₁ d') :=
  Bd.mul1 (vW_nonneg hr.le σ μ₀) (vW_nonneg hr.le σ μ₀) (fun p q => vW_add hr.le hσ μ₀ p q) hF.c
    (Bd.Bop_vW hr hω (bd_M hr hσ hF hk hd))

/-- **`δG` in the centred weight**: `Bd (vW r σ μ₀) (op · K) δG` with the program's `op = c²/r + d₀(cW + rG)/2`
(`d₀` from `dE_bd`: `D = d₀ K`). -/
theorem delta_bd (hr : 0 < r) (hσ : 0 ≤ σ) {e : ℝ} {ω : ℝ} (hω : ω ≠ 0) {Y E : S ρ} {cn Wn Gn y1 z1 r1 : ℝ}
    (hF : FieldBd r σ e (ω : ℂ) Y E cn Wn Gn y1 z1 r1) {K : ℝ} {k₁ d' : S ρ} (hk : Bd (vW r σ μ₀) K k₁)
    (hd : Bd (vW r σ μ₀) (d0B r cn Wn y1 z1 r1 * K) d') :
    Bd (vW r σ μ₀) (opB r cn Wn Gn y1 z1 r1 * K) (deltaG (ω : ℂ) Y E k₁ d') := by
  rw [deltaG_eq]
  have h := (bd_T1 hr hσ hF hd).add (vW_nonneg hr.le σ μ₀) (bd_T2 hr hσ hω hF hk hd)
  refine h.mono_C (le_of_eq ?_)
  unfold opB
  field_simp
  ring

end Delta

end DSS.NKWideDelta
