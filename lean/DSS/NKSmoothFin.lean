import DSS.NKSmooth

/-!
# Smoothness in `θ` at finite `D` with interior radii (proof/A_all.md §2 and §6; proof/FORMAL.md row 73; #1329)

At `e > 0` the multiplier of `A_e` is `(1 + e(2j+1))/(2j+1+iμω)`: it gains `(1+|μ|)^{-1}` but its numerator grows with the
power `j`. So one step of the bootstrap `Y = A_e(cZ)` costs a little radius: from the weight `ρ₁^j (1+|μ|)^k` of `G = cZ` it gives
the weight `s^j (1+|μ|)^{k+1}` of `Y` for every `s < ρ₁` (`wfin_gain`, the factor `(1 + e(2j+1)) (s/ρ₁)^j` is bounded).

`WFin s k f` says `Σ |f_{jμ}| s^j (1+|μ|)^k < ∞`. Proved here, no hypothesis beyond the zero of `F`:

* `wfin_one`: **for every zero at every `e ≥ 0` and every `s < ρ`, `Y` has `WFin s 1`** (the first `θ`-derivative, with radius `s`).
* `wfin_fields`: if `Y` and `E` have `WFin s k` then so have `c`, `W = cY`, `Z = B(ω)W` and `G = cZ`: the algebra `Sp s k` with its
  products, `exp` and `B` (the inclusion of radii `embR` commutes with all of them).
* `regFin_of_zero`: **for a zero `(Y, ω)` of `F` at `e ≥ 0` with the hypothesis `EfixReg` below, `Y` has `WFin s k` for every
  `s < ρ` and every `k`**, hence so have `E`, `c`, `W`, `Z`, `G` (`regFields_of_zero`).
* `efixReg_zero`: at `e = 0` the hypothesis holds (`E = Y²/2`), with no assumption.

**Hypothesis `EfixReg e ω Y`** (stands for something not proved in Lean): the fixed point `E = Efix Y` of `Φ` is as regular as
`Y`: if `Y` has `WFin s k` (`s < ρ`) then so has `E`. At `e = 0` it is trivial. At `e > 0` it is the statement that the
implicit function `Y ↦ Efix Y` maps the weighted space `(s, k)` into itself, which needs the contraction of `Φ` in that
weight (the program checks `q < 1` in the weight `k = 0` only). The route to prove it: the implicit function theorem for
`E − Φ(E; Y)` on `S_s`, which is `C^∞` with the derivative `1 − Φ_E` invertible (`‖Φ_E‖ ≤ ½‖Z₁‖‖W‖ + ‖R₁‖ < 1` is
monotone in the radius), and the rotation `θ ↦ θ + t`, a group of isometries that commutes with `Φ`: `t ↦ T_t E = E*(T_t Y)`
is then as smooth as `t ↦ T_t Y`.
-/

set_option linter.unusedSectionVars false

namespace DSS.NKAlgebra

open UniformSpace

section Radius

variable {ρ s : ℝ} [Fact (0 < ρ)] [Fact (0 < s)]

theorem wt_radius_le (hs : s ≤ ρ) (k : ℕ) : ∀ p, wt s k p ≤ wt ρ k p := fun p => by
  have hs0 := Fact.out (p := 0 < s)
  simp only [wt_apply]
  exact mul_le_mul_of_nonneg_right (pow_le_pow_left₀ hs0.le hs _) (by positivity)

/-- The inclusion of the algebra of radius `ρ` in that of a smaller radius `s`. -/
noncomputable def embR (hs : s ≤ ρ) : S ρ →+* S s := Alg.emb (wt_radius_le hs 0)

theorem coef_embR (hs : s ≤ ρ) (f : S ρ) (p : Idx) : Alg.coef p (embR hs f) = Alg.coef p f := Alg.coef_emb _ f p

theorem embR_smul (hs : s ≤ ρ) (a : ℂ) (f : S ρ) : embR hs (a • f) = a • embR hs f :=
  Alg.ext_coef fun p => by simp [coef_embR]

theorem embR_integ (hs : s ≤ ρ) (f : S ρ) : embR hs (integ ρ 0 f) = integ s 0 (embR hs f) := by
  refine Alg.ext_coef fun ⟨j, μ⟩ => ?_
  rcases j with _ | j
  · rw [coef_embR, coef_integ_zero, coef_integ_zero]
  · rw [coef_embR, coef_integ, coef_integ, coef_embR]

theorem embR_Bop (hs : s ≤ ρ) {ω : ℂ} (hω : ω.re ≠ 0) (f : S ρ) : embR hs (Bop ρ 0 ω f) = Bop s 0 ω (embR hs f) := by
  refine Alg.ext_coef fun ⟨j, μ⟩ => ?_
  rw [coef_embR, coef_Bop ρ 0 ω hω, coef_Bop s 0 ω hω, coef_embR]

theorem embR_exp (hs : s ≤ ρ) (a : S ρ) : embR hs (NormedSpace.exp a) = NormedSpace.exp (embR hs a) :=
  NormedSpace.map_exp_of_mem_ball (𝕂 := ℂ) (embR hs) (Alg.continuous_emb _) a
    ((NormedSpace.expSeries_radius_eq_top ℂ (S ρ)).symm ▸ edist_lt_top _ _)

theorem embR_cOf (hs : s ≤ ρ) (E : S ρ) : embR hs (cOf ρ E) = cOf s (embR hs E) := by
  unfold cOf
  rw [embR_exp, embR_smul, embR_integ]

end Radius

section WFin

variable {ρ : ℝ} [Fact (0 < ρ)]

/-- `Σ |f_{jμ}| s^j (1+|μ|)^k < ∞`. -/
def WFin (s : ℝ) (k : ℕ) (f : S ρ) : Prop := Summable fun p : Idx => ‖Alg.coef p f‖ * wt s k p

theorem wfin_mono {s s' : ℝ} (hs' : 0 ≤ s') (hs : s' ≤ s) {k : ℕ} {f : S ρ} (h : WFin s k f) : WFin s' k f := by
  refine Summable.of_nonneg_of_le (fun p => ?_) (fun p => ?_) h
  · have : 0 ≤ wt s' k p := by simp only [wt_apply]; positivity
    positivity
  · refine mul_le_mul_of_nonneg_left ?_ (norm_nonneg _)
    simp only [wt_apply]
    exact mul_le_mul_of_nonneg_right (pow_le_pow_left₀ hs' hs _) (by positivity)

theorem wfin_zero_of_le {s : ℝ} (hs0 : 0 ≤ s) (hs : s ≤ ρ) (f : S ρ) : WFin s 0 f :=
  wfin_mono hs0 hs (Alg.summable_coef f)

theorem wfin_iff {s : ℝ} [Fact (0 < s)] (k : ℕ) (f : S ρ) : WFin s k f ↔ ∃ fk : Sp s k, ∀ p, Alg.coef p fk = Alg.coef p f := by
  constructor
  · intro h
    exact Alg.exists_ofCoeff (w := wt s k) (fun p => Alg.coef p f) h
  · rintro ⟨fk, hfk⟩
    exact (Alg.summable_coef fk).congr fun p => by rw [hfk]

variable {s : ℝ} [Fact (0 < s)]

/-- **The fields of `Y` and `E` have the weight of `Y` and `E`**: `c`, `W = cY`, `Z = B(ω)W`, `G = cZ`. -/
theorem wfin_fields (hs : s ≤ ρ) {ω : ℂ} (hω : ω.re ≠ 0) {Y E : S ρ} {k : ℕ} (hY : WFin s k Y) (hE : WFin s k E) :
    WFin s k (cOf ρ E) ∧ WFin s k (Wof ρ Y E) ∧ WFin s k (Zof ρ ω Y E) ∧ WFin s k (Gof ρ ω Y E) := by
  obtain ⟨Yk, hYk⟩ := (wfin_iff k Y).1 hY
  obtain ⟨Ek, hEk⟩ := (wfin_iff k E).1 hE
  have hYe : embK k Yk = embR hs Y := Alg.ext_coef fun p => by rw [coef_embK, coef_embR, hYk]
  have hEe : embK k Ek = embR hs E := Alg.ext_coef fun p => by rw [coef_embK, coef_embR, hEk]
  have key : ∀ (fk : Sp s k) (f : S ρ), embK k fk = embR hs f → WFin s k f := fun fk f h =>
    (wfin_iff k f).2 ⟨fk, fun p => by
      have := congrArg (Alg.coef p) h
      rwa [coef_embK, coef_embR] at this⟩
  have hc : embK k (cK k Ek) = embR hs (cOf ρ E) := by rw [embK_cK, hEe, embR_cOf]
  have hW : embK k (cK k Ek * Yk) = embR hs (Wof ρ Y E) := by
    rw [map_mul, hc, hYe]; unfold Wof; rw [map_mul]
  have hZ : embK k (Bop s k ω (cK k Ek * Yk)) = embR hs (Zof ρ ω Y E) := by
    rw [embK_Bop k hω, hW]; unfold Zof; rw [embR_Bop hs hω]
  have hG : embK k (cK k Ek * Bop s k ω (cK k Ek * Yk)) = embR hs (Gof ρ ω Y E) := by
    rw [map_mul, hc, hZ]; unfold Gof; rw [map_mul]
  exact ⟨key _ _ hc, key _ _ hW, key _ _ hZ, key _ _ hG⟩

end WFin

section Gain

variable {ρ : ℝ} [Fact (0 < ρ)]

theorem exists_geom_bound (e r : ℝ) (he : 0 ≤ e) (hr0 : 0 ≤ r) (hr : r < 1) :
    ∃ C : ℝ, ∀ j : ℕ, (1 + e * (2 * (j : ℝ) + 1)) * r ^ j ≤ C := by
  have h1 : Summable fun j : ℕ => (1 + e) * r ^ j := (summable_geometric_of_lt_one hr0 hr).mul_left _
  have hn : ‖r‖ < 1 := by rw [Real.norm_of_nonneg hr0]; exact hr
  have h2 : Summable fun j : ℕ => (2 * e) * ((j : ℝ) ^ 1 * r ^ j) :=
    (summable_pow_mul_geometric_of_norm_lt_one 1 hn).mul_left _
  have hs := h1.add h2
  have hnn : ∀ i : ℕ, 0 ≤ (1 + e) * r ^ i + (2 * e) * ((i : ℝ) ^ 1 * r ^ i) := fun i => by positivity
  refine ⟨∑' i : ℕ, ((1 + e) * r ^ i + (2 * e) * ((i : ℝ) ^ 1 * r ^ i)), fun j => ?_⟩
  have h3 := hs.le_tsum j (fun i _ => hnn i)
  have h4 : (1 + e * (2 * (j : ℝ) + 1)) * r ^ j = (1 + e) * r ^ j + (2 * e) * ((j : ℝ) ^ 1 * r ^ j) := by ring
  rw [h4]
  exact h3

/-- **The gain of `A_e` costs a little radius**: if `Y = A_e(ω) G` and `G` has `WFin s₁ k`, then `Y` has `WFin s (k+1)` for
every `s < s₁`. -/
theorem wfin_gain {e : ℝ} (he : 0 ≤ e) {ω : ℝ} (hω : ω ≠ 0) {Y G : S ρ} (hY : Y = Aop ρ 0 e (ω : ℂ) G)
    {s s₁ : ℝ} (hs : 0 < s) (hss : s < s₁) {k : ℕ} (hG : WFin s₁ k G) : WFin s (k + 1) Y := by
  have hωre : (ω : ℂ).re ≠ 0 := by simpa using hω
  have hs₁ : 0 < s₁ := hs.trans hss
  obtain ⟨C, hC⟩ := exists_geom_bound e (s / s₁) he (div_nonneg hs.le hs₁.le) ((div_lt_one hs₁).2 hss)
  refine Summable.of_nonneg_of_le (fun p => ?_) (fun p => ?_) (hG.mul_left (C * (1 + 1 / |ω|)))
  · have : 0 ≤ wt s (k + 1) p := by simp only [wt_apply]; positivity
    positivity
  · obtain ⟨j, μ⟩ := p
    have hcoef : Alg.coef (j, μ) Y = (1 + (e : ℂ) * (2 * (j : ℂ) + 1)) / ((2 * (j : ℂ) + 1) + Complex.I * (μ : ℂ) * (ω : ℂ)) *
        Alg.coef (j, μ) G := by
      have h := congrArg (Alg.coef (j, μ)) hY
      rw [coef_Aop ρ 0 e (ω : ℂ) hωre] at h
      exact h
    have hnum : ‖(1 + (e : ℂ) * (2 * (j : ℂ) + 1))‖ = 1 + e * (2 * (j : ℝ) + 1) := by
      have : (1 + (e : ℂ) * (2 * (j : ℂ) + 1)) = ((1 + e * (2 * (j : ℝ) + 1) : ℝ) : ℂ) := by push_cast; ring
      rw [this, Complex.norm_real, Real.norm_of_nonneg (by positivity)]
    have hb := gain_bound hω j μ
    rw [norm_div, norm_one] at hb
    have hw : wt s (k + 1) (j, μ) = (s / s₁) ^ j * wt s₁ k (j, μ) * (1 + |(μ : ℝ)|) := by
      simp only [wt_apply, div_pow]
      field_simp
      ring
    have hD : 0 < ‖(2 * (j : ℂ) + 1) + Complex.I * (μ : ℂ) * (ω : ℂ)‖ := by
      have h1 : (1 : ℝ) ≤ ‖(2 * (j : ℂ) + 1) + Complex.I * (μ : ℂ) * (ω : ℂ)‖ := by
        have := Complex.abs_re_le_norm ((2 * (j : ℂ) + 1) + Complex.I * (μ : ℂ) * (ω : ℂ))
        have hre : ((2 * (j : ℂ) + 1) + Complex.I * (μ : ℂ) * (ω : ℂ)).re = 2 * (j : ℝ) + 1 := by simp
        rw [hre, abs_of_pos (by positivity)] at this
        linarith [(Nat.cast_nonneg j : (0 : ℝ) ≤ j)]
      linarith
    set D := ‖(2 * (j : ℂ) + 1) + Complex.I * (μ : ℂ) * (ω : ℂ)‖ with hDdef
    rw [hcoef, norm_mul, norm_div, hnum, hw]
    have hw0 : 0 ≤ wt s₁ k (j, μ) := by simp only [wt_apply]; positivity
    have hG0 : 0 ≤ ‖Alg.coef (j, μ) G‖ * wt s₁ k (j, μ) := mul_nonneg (norm_nonneg _) hw0
    have h1 := hC j
    have h1' : 0 ≤ (1 + e * (2 * (j : ℝ) + 1)) * (s / s₁) ^ j := by positivity
    have h2' : 0 ≤ (1 + |(μ : ℝ)|) * (1 / D) := by positivity
    calc (1 + e * (2 * (j : ℝ) + 1)) / D * ‖Alg.coef (j, μ) G‖ * ((s / s₁) ^ j * wt s₁ k (j, μ) * (1 + |(μ : ℝ)|))
        = ((1 + e * (2 * (j : ℝ) + 1)) * (s / s₁) ^ j) * ((1 + |(μ : ℝ)|) * (1 / D)) *
            (‖Alg.coef (j, μ) G‖ * wt s₁ k (j, μ)) := by ring
      _ ≤ (C * (1 + 1 / |ω|)) * (‖Alg.coef (j, μ) G‖ * wt s₁ k (j, μ)) :=
          mul_le_mul_of_nonneg_right (mul_le_mul h1 hb h2' (h1'.trans h1)) hG0

end Gain

section Zero

variable {ρ : ℝ} [Fact (0 < ρ)]

/-- **Hypothesis (regularity of the field `E`)**: if `Y` has `WFin s k` for `s < ρ`, so has `E = Efix Y`. Trivial at `e = 0`
(`efixReg_zero`); at `e > 0` not proved here (see the file's docstring for the route). -/
def EfixReg (e : ℝ) (ω : ℂ) (Y : S ρ) : Prop :=
  ∀ s : ℝ, 0 < s → s < ρ → ∀ k : ℕ, WFin s k Y → WFin s k (Efix ρ e ω Y)

theorem midpoint_lt {s : ℝ} (hs : s < ρ) : s < (s + ρ) / 2 ∧ (s + ρ) / 2 < ρ := ⟨by linarith, by linarith⟩

/-- **The first `θ`-derivative with interior radius, at every `e ≥ 0`, no hypothesis**: `Y` has `WFin s 1` for every
`s < ρ`. -/
theorem wfin_one {e : ℝ} (he : 0 ≤ e) {ω : ℝ} (hω : ω ≠ 0) {Y : S ρ} (hz : (Fmap ρ e (Y, (ω : ℂ))).1 = 0) {s : ℝ}
    (hs : 0 < s) (hsρ : s < ρ) : WFin s 1 Y := by
  have hY : Y = Aop ρ 0 e (ω : ℂ) (Gof ρ (ω : ℂ) Y (Efix ρ e (ω : ℂ) Y)) := sub_eq_zero.1 hz
  have hmid := midpoint_lt hsρ
  exact wfin_gain he hω hY hs hmid.1 (wfin_zero_of_le (hs.trans hmid.1).le hmid.2.le _)

/-- **Every weight at every interior radius, from the regularity of `E`**: a zero of `F` at `e ≥ 0` with `EfixReg`. -/
theorem regFin_of_zero {e : ℝ} (he : 0 ≤ e) {ω : ℝ} (hω : ω ≠ 0) {Y : S ρ} (hz : (Fmap ρ e (Y, (ω : ℂ))).1 = 0)
    (hE : EfixReg e (ω : ℂ) Y) : ∀ s : ℝ, 0 < s → s < ρ → ∀ k : ℕ, WFin s k Y := by
  have hY : Y = Aop ρ 0 e (ω : ℂ) (Gof ρ (ω : ℂ) Y (Efix ρ e (ω : ℂ) Y)) := sub_eq_zero.1 hz
  have hωre : (ω : ℂ).re ≠ 0 := by simpa using hω
  intro s hs hsρ k
  induction k generalizing s with
  | zero => exact wfin_zero_of_le hs.le hsρ.le Y
  | succ k ih =>
    have hmid := midpoint_lt hsρ
    have hs₁ : 0 < (s + ρ) / 2 := by linarith
    have : Fact (0 < (s + ρ) / 2) := ⟨hs₁⟩
    have hYk := ih _ hs₁ hmid.2
    have hEk := hE _ hs₁ hmid.2 k hYk
    exact wfin_gain he hω hY hs hmid.1 (wfin_fields hmid.2.le hωre hYk hEk).2.2.2

/-- **All the fields at every weight and interior radius**: `Y`, `E`, `c`, `W`, `Z`, `G` of a zero with `EfixReg`. -/
theorem regFields_of_zero {e : ℝ} (he : 0 ≤ e) {ω : ℝ} (hω : ω ≠ 0) {Y : S ρ} (hz : (Fmap ρ e (Y, (ω : ℂ))).1 = 0)
    (hE : EfixReg e (ω : ℂ) Y) {s : ℝ} (hs : 0 < s) (hsρ : s < ρ) (k : ℕ) :
    WFin s k Y ∧ WFin s k (Efix ρ e (ω : ℂ) Y) ∧ WFin s k (cOf ρ (Efix ρ e (ω : ℂ) Y)) ∧
      WFin s k (Zof ρ (ω : ℂ) Y (Efix ρ e (ω : ℂ) Y)) ∧ WFin s k (Gof ρ (ω : ℂ) Y (Efix ρ e (ω : ℂ) Y)) := by
  have : Fact (0 < s) := ⟨hs⟩
  have hωre : (ω : ℂ).re ≠ 0 := by simpa using hω
  have hY := regFin_of_zero he hω hz hE s hs hsρ k
  have hEk := hE s hs hsρ k hY
  obtain ⟨hc, -, hZ, hG⟩ := wfin_fields hsρ.le hωre hY hEk
  exact ⟨hY, hEk, hc, hZ, hG⟩

/-- **At `e = 0` the hypothesis holds**: `E = Y²/2`. -/
theorem efixReg_zero (ω : ℂ) (Y : S ρ) : EfixReg 0 ω Y := by
  intro s hs hsρ k hY
  have : Fact (0 < s) := ⟨hs⟩
  obtain ⟨Yk, hYk⟩ := (wfin_iff k Y).1 hY
  refine (wfin_iff k _).2 ⟨(1 / 2 : ℂ) • (Yk * Yk), fun p => ?_⟩
  have hYe : embK k Yk = embR hsρ.le Y := Alg.ext_coef fun p => by rw [coef_embK, coef_embR, hYk]
  have h : embK k ((1 / 2 : ℂ) • (Yk * Yk)) = embR hsρ.le (Efix ρ 0 ω Y) := by
    rw [Efix_zero, embK_smul, map_mul, hYe, embR_smul, map_mul]
  have := congrArg (Alg.coef p) h
  rwa [coef_embK, coef_embR] at this

/-- **At `e = 0`, every weight at every interior radius, no hypothesis** (the radius-`ρ` version is `regAll_of_zero`). -/
theorem regFin_of_zero_inf {ω : ℝ} (hω : ω ≠ 0) {Y : S ρ} (hz : (Fmap ρ 0 (Y, (ω : ℂ))).1 = 0) :
    ∀ s : ℝ, 0 < s → s < ρ → ∀ k : ℕ, WFin s k Y :=
  regFin_of_zero le_rfl hω hz (efixReg_zero _ _)

end Zero

end DSS.NKAlgebra
