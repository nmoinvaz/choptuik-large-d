import DSS.NKSmoothFin

/-!
# The columns lemma (proof/A_all.md §3, "The norm |x| is a sum over coefficients, so Z is the largest column"; row 74; #1329)

`EOdd ρ` is `𝒜₁ × ℂ` with the norm `‖Y‖ + |ω|`, `‖Y‖ = Σ |Y_{jμ}| ρ^j`. The *columns* are the unit vectors of that
norm: `colY ρ p` (`u^j e^{iμθ}`, `μ` odd, norm `ρ^j`) and `colW ρ` (`(0, 1)`, norm `1`).

* `opNorm_le_columns`: **`‖T‖ ≤ Z` for `T : EOdd →L EOdd` as soon as `‖T colY p‖ ≤ Z ρ^j` for every odd column and
  `‖T colW‖ ≤ Z`.** It is the form in which `BoxHyp.contr` (`‖1 − X dF(x₀)‖ ≤ Z`) and `BoxHyp.curv` are used: the program's
  `Z` is the largest of `|(1 − X′F′(x₀)) e|` over the columns `e` (by the reflection only `μ > 0`).
* `opNorm_le_columns_scaled`: the same for the columns of norm one (`‖T (ρ^{-j} colY p)‖ ≤ Z`).

No hypothesis. The proof: the partial sums of `Σ Y_{jμ} u^j e^{iμθ}` converge to `Y` in `𝒜` (the series of the norms is
summable), so `T x` is the limit of `T` of the partial sums, each at most `Z(Σ_{p∈S} |Y_p|ρ^j + |ω|) ≤ Z‖x‖`.
-/

set_option linter.unusedSectionVars false

namespace DSS.NKAlgebra

open Filter Topology UniformSpace

section Columns

variable {ρ : ℝ} [Fact (0 < ρ)]

theorem hasSum_single_coef (f : S ρ) :
    HasSum (fun p : Idx => ((Fin1.single p (Alg.coef p f) : Fin1 (wt ρ 0)) : S ρ)) f := by
  have hs : Summable fun p : Idx => ((Fin1.single p (Alg.coef p f) : Fin1 (wt ρ 0)) : S ρ) :=
    Summable.of_norm (by
      refine (Alg.summable_coef f).congr fun p => ?_
      rw [Alg.norm_ofFin, Fin1.norm_single])
  have heq : ∑' p : Idx, ((Fin1.single p (Alg.coef p f) : Fin1 (wt ρ 0)) : S ρ) = f := by
    refine Alg.ext_coef fun q => ?_
    rw [(Alg.coef q).map_tsum hs]
    simp only [Alg.coef_coe, Fin1.cf_single, Finsupp.single_apply]
    rw [tsum_eq_single q]
    · simp
    · intro p hp
      simp [hp]
  have h := hs.hasSum
  rwa [heq] at h

theorem single_eq_smul (p : Idx) (a : ℂ) :
    (Fin1.single p a : Fin1 (wt ρ 0)) = a • (Fin1.single p 1 : Fin1 (wt ρ 0)) :=
  Fin1.ext fun q => by simp [Finsupp.single_apply]

/-- The vector `(u^j e^{iμθ}, 0)` of `EOdd` (`μ` odd). -/
noncomputable def colY (p : Idx) (hp : ¬ Even p.2) : EOdd ρ :=
  ⟨(thetaX ρ).symm (((Fin1.single p 1 : Fin1 (wt ρ 0)) : S ρ), 0), fun j μ hμ => by
    simp only [ContinuousLinearEquiv.apply_symm_apply, Alg.coef_coe, Fin1.cf_single, Finsupp.single_apply]
    have : p ≠ (j, μ) := fun h => hp (by rw [h]; exact hμ)
    simp [this]⟩

/-- The vector `(0, 1)` of `EOdd`: the column of `ω`. -/
noncomputable def colW : EOdd ρ :=
  ⟨(thetaX ρ).symm (0, 1), fun j μ _ => by simp⟩

theorem norm_colY (p : Idx) (hp : ¬ Even p.2) : ‖colY (ρ := ρ) p hp‖ = ρ ^ p.1 := by
  show ‖((colY p hp : EOdd ρ) : XP ρ)‖ = _
  rw [norm_XP]
  simp only [colY, ContinuousLinearEquiv.apply_symm_apply, norm_zero, add_zero, Alg.norm_ofFin, Fin1.norm_single,
    norm_one, one_mul, wt_apply, pow_zero, mul_one]

theorem norm_colW : ‖colW (ρ := ρ)‖ = 1 := by
  show ‖((colW : EOdd ρ) : XP ρ)‖ = _
  rw [norm_XP]
  simp [colW]

/-- A column or zero: `colY` for odd `μ`, `0` for even. -/
noncomputable def colY' (p : Idx) : EOdd ρ := if h : ¬ Even p.2 then colY p h else 0

theorem symm_single (p : Idx) (a : ℂ) :
    (thetaX ρ).symm (((Fin1.single p a : Fin1 (wt ρ 0)) : S ρ), 0) =
      a • (thetaX ρ).symm (((Fin1.single p 1 : Fin1 (wt ρ 0)) : S ρ), 0) := by
  rw [← map_smul]
  congr 1
  rw [single_eq_smul, ← Alg.ofFin_apply, ← Alg.ofFin_apply, map_smul]
  ext <;> simp

theorem coe_colY' (p : Idx) (a : ℂ) (ha : Even p.2 → a = 0) :
    ((a • colY' p : EOdd ρ) : XP ρ) = (thetaX ρ).symm (((Fin1.single p a : Fin1 (wt ρ 0)) : S ρ), 0) := by
  rw [symm_single]
  unfold colY'
  by_cases h : Even p.2
  · have := ha h
    subst this
    simp
  · simp [h, colY]

/-- **The columns lemma**: an operator on `EOdd ρ` whose columns have norm at most `Z` times their size has norm at most `Z`. -/
theorem opNorm_le_columns (T : EOdd ρ →L[ℂ] EOdd ρ) {Z : ℝ} (hZ : 0 ≤ Z)
    (hY : ∀ (p : Idx) (hp : ¬ Even p.2), ‖T (colY p hp)‖ ≤ Z * ρ ^ p.1) (hω : ‖T colW‖ ≤ Z) : ‖T‖ ≤ Z := by
  refine ContinuousLinearMap.opNorm_le_bound _ hZ fun x => ?_
  set Y := (thetaX ρ (x : XP ρ)).1 with hYdef
  set ω := (thetaX ρ (x : XP ρ)).2 with hωdef
  have hxn : ‖x‖ = ‖Y‖ + ‖ω‖ := by
    show ‖(x : XP ρ)‖ = _
    exact norm_XP ρ _
  have hodd : ∀ p : Idx, Even p.2 → Alg.coef p Y = 0 := fun p hp => x.2 p.1 p.2 hp
  let xS : Finset Idx → EOdd ρ := fun F => (∑ p ∈ F, Alg.coef p Y • colY' p) + ω • colW
  have hcoe : ∀ F : Finset Idx, ((xS F : EOdd ρ) : XP ρ) =
      (thetaX ρ).symm (∑ p ∈ F, ((Fin1.single p (Alg.coef p Y) : Fin1 (wt ρ 0)) : S ρ), ω) := by
    intro F
    simp only [xS, Submodule.coe_add, Submodule.coe_sum]
    rw [Finset.sum_congr rfl fun p _ => coe_colY' p (Alg.coef p Y) (hodd p)]
    have h1 : (thetaX ρ).symm (0, ω) = ((ω • colW : EOdd ρ) : XP ρ) := by
      simp [colW, ← map_smul]
    rw [← map_sum, ← h1, ← map_add]
    congr 1
    ext <;> simp [Prod.fst_sum, Prod.snd_sum]
  have hbound : ∀ F : Finset Idx, ‖T (xS F)‖ ≤ Z * ‖x‖ := by
    intro F
    have h1 : ‖T (xS F)‖ ≤ ∑ p ∈ F, ‖Alg.coef p Y‖ * (Z * ρ ^ p.1) + ‖ω‖ * Z := by
      simp only [xS, map_add, map_sum, map_smul]
      refine (norm_add_le _ _).trans (add_le_add ((norm_sum_le _ _).trans (Finset.sum_le_sum fun p _ => ?_)) ?_)
      · rw [norm_smul]
        refine mul_le_mul_of_nonneg_left ?_ (norm_nonneg _)
        unfold colY'
        by_cases h : Even p.2
        · simp [h]; exact mul_nonneg hZ (pow_nonneg (Fact.out (p := 0 < ρ)).le _)
        · simp only [h, not_false_eq_true, ↓reduceDIte]; exact hY p h
      · rw [norm_smul]
        exact mul_le_mul_of_nonneg_left hω (norm_nonneg _)
    have h2 : ∑ p ∈ F, ‖Alg.coef p Y‖ * (Z * ρ ^ p.1) ≤ Z * ‖Y‖ := by
      have := Alg.sum_le_norm Y F
      have h3 : ∑ p ∈ F, ‖Alg.coef p Y‖ * (Z * ρ ^ p.1) = Z * ∑ p ∈ F, ‖Alg.coef p Y‖ * wt ρ 0 p := by
        rw [Finset.mul_sum]
        refine Finset.sum_congr rfl fun p _ => ?_
        simp only [wt_apply, pow_zero, mul_one]; ring
      rw [h3]
      exact mul_le_mul_of_nonneg_left this hZ
    rw [hxn]
    nlinarith
  have htend : Tendsto xS atTop (𝓝 x) := by
    rw [tendsto_subtype_rng]
    have hx : (x : XP ρ) = (thetaX ρ).symm (Y, ω) := by simp [hYdef, hωdef]
    rw [hx]
    have hS := hasSum_single_coef Y
    have : Tendsto (fun F : Finset Idx => ((xS F : EOdd ρ) : XP ρ)) atTop
        (𝓝 ((thetaX ρ).symm (Y, ω))) := by
      simp_rw [hcoe]
      exact ((thetaX ρ).symm.continuous.tendsto _).comp (hS.prodMk_nhds (tendsto_const_nhds (x := ω)))
    exact this
  have h3 : Tendsto (fun F => ‖T (xS F)‖) atTop (𝓝 ‖T x‖) :=
    (continuous_norm.tendsto _).comp ((T.continuous.tendsto _).comp htend)
  exact le_of_tendsto h3 (Eventually.of_forall hbound)

/-- **The columns lemma with unit columns**: `‖T (ρ^{-j} colY p)‖ ≤ Z` (the note's "unit vectors `e`"). -/
theorem opNorm_le_columns_scaled (T : EOdd ρ →L[ℂ] EOdd ρ) {Z : ℝ} (hZ : 0 ≤ Z)
    (hY : ∀ (p : Idx) (hp : ¬ Even p.2), ‖T ((((ρ ^ p.1)⁻¹ : ℝ) : ℂ) • colY p hp)‖ ≤ Z) (hω : ‖T colW‖ ≤ Z) :
    ‖T‖ ≤ Z := by
  have hρ := Fact.out (p := 0 < ρ)
  refine opNorm_le_columns T hZ (fun p hp => ?_) hω
  have hpos : 0 < ρ ^ p.1 := pow_pos hρ _
  have h := hY p hp
  rw [map_smul, norm_smul, Complex.norm_real, Real.norm_of_nonneg (inv_nonneg.2 hpos.le)] at h
  have := mul_le_mul_of_nonneg_left h hpos.le
  rw [← mul_assoc, mul_inv_cancel₀ hpos.ne', one_mul] at this
  linarith

/-- **`BoxHyp.contr` as a statement on columns**: `‖1 − X dF(x₀)‖ ≤ Z` from the bound of every column of `1 − X dF(x₀)`. -/
theorem contr_of_columns (X dF : EOdd ρ →L[ℂ] EOdd ρ) {Z : ℝ} (hZ : 0 ≤ Z)
    (hY : ∀ (p : Idx) (hp : ¬ Even p.2), ‖(ContinuousLinearMap.id ℂ (EOdd ρ) - X ∘L dF) (colY p hp)‖ ≤ Z * ρ ^ p.1)
    (hω : ‖(ContinuousLinearMap.id ℂ (EOdd ρ) - X ∘L dF) colW‖ ≤ Z) : ‖ContinuousLinearMap.id ℂ (EOdd ρ) - X ∘L dF‖ ≤ Z :=
  opNorm_le_columns _ hZ hY hω

end Columns

end DSS.NKAlgebra
