import DSS.NKBindForm
import DSS.NKWideB


/-!
# The norm of `X̂(s)` on the ellipse from the stored matrices (proof/A_all.md §7 "|X′| ≤ max(1, Σ‖X_k‖ t_k)"; nk_box.py:125 `XO`; #1329, leanbind)

`opNorm_le_columns_XP`: the columns lemma on all of `XP ρ` (every harmonic). `blockOp_unit`: `X_k` on the unit vector at `c` of the block is
`Σ_i M_{k,i,c} u_i` (the identity part cancels). `XhPoly_norm_le`: if `Σ_{i∈S} |M_k(i, c)| ≤ nM_k` for every column `c` of the block, then
`‖X̂(s)‖ ≤ max(1, Σ_k t_k nM_k)` on the ellipse, `t_k = (ϱ^k + ϱ^{-k})/2` (`hXO` of `B_colY`, `fcol_bound_om`; `nM` the program's `nX`).
`XhPoly_diag_le`: a diagonal operator `D` (multiplier `d p`) followed by `X̂(w)` has norm at most `XD` if `|d p| ≤ XD` outside the block and `|d p|` times the
weighted column sum `Σ_i |Σ_k T_k(w) M_k(i, p)|` is at most `XD` on it. `hXA_of_cols`, `hXAd_of_cols`: `hXA` and `hXAd` of `tau_col` for `A` and `Ȧ`, from `XA ≥ 1 + e`
(the harmonics outside the block, even ones too: `norm_a_le_one_add`) and the weighted column sums of the block; `XAd = XA/|ω|`.
-/

set_option linter.unusedSectionVars false
set_option maxHeartbeats 800000

namespace DSS.NKBindNorm

open Metric Set Filter Topology DSS.NKAlgebra DSS.NKConcrete DSS.NKReal DSS.NKBindForm

variable {ρ : ℝ} [Fact (0 < ρ)]

/-- **The columns lemma on all of `XP ρ`** (every harmonic, even ones included): `‖T‖ ≤ Z` if `‖T u^j e^{iμθ}‖ ≤ Z ρ^j` for every `(j, μ)`
and `‖T (0, 1)‖ ≤ Z`. The proof of `opNorm_le_columns` without the parity. -/
theorem opNorm_le_columns_XP (T : XP ρ →L[ℂ] XP ρ) {Z : ℝ} (hZ : 0 ≤ Z)
    (hY : ∀ p : Idx, ‖T ((thetaX ρ).symm (((Fin1.single p 1 : Fin1 (wt ρ 0)) : S ρ), 0))‖ ≤ Z * ρ ^ p.1)
    (hω : ‖T ((thetaX ρ).symm (0, 1))‖ ≤ Z) : ‖T‖ ≤ Z := by
  refine ContinuousLinearMap.opNorm_le_bound _ hZ fun x => ?_
  set Y := (thetaX ρ x).1 with hYdef
  set ω := (thetaX ρ x).2 with hωdef
  have hxn : ‖x‖ = ‖Y‖ + ‖ω‖ := norm_XP ρ _
  let xS : Finset Idx → XP ρ := fun F => (thetaX ρ).symm (∑ p ∈ F, ((Fin1.single p (Alg.coef p Y) : Fin1 (wt ρ 0)) : S ρ), ω)
  have hdec : ∀ F : Finset Idx, xS F = (∑ p ∈ F, Alg.coef p Y • (thetaX ρ).symm (((Fin1.single p 1 : Fin1 (wt ρ 0)) : S ρ), 0)) +
      ω • (thetaX ρ).symm (0, 1) := by
    intro F
    simp only [xS]
    rw [← Finset.sum_congr rfl fun p _ => symm_single p (Alg.coef p Y), ← map_smul, ← map_sum, ← map_add]
    congr 1
    ext <;> simp [Prod.fst_sum, Prod.snd_sum]
  have hbound : ∀ F : Finset Idx, ‖T (xS F)‖ ≤ Z * ‖x‖ := by
    intro F
    rw [hdec, map_add, map_sum]
    have h1 : ‖∑ p ∈ F, T (Alg.coef p Y • (thetaX ρ).symm (((Fin1.single p 1 : Fin1 (wt ρ 0)) : S ρ), 0))‖ ≤
        ∑ p ∈ F, ‖Alg.coef p Y‖ * (Z * ρ ^ p.1) := by
      refine (norm_sum_le _ _).trans (Finset.sum_le_sum fun p _ => ?_)
      rw [map_smul, norm_smul]
      exact mul_le_mul_of_nonneg_left (hY p) (norm_nonneg _)
    have h2 : ∑ p ∈ F, ‖Alg.coef p Y‖ * (Z * ρ ^ p.1) ≤ Z * ‖Y‖ := by
      have := Alg.sum_le_norm Y F
      have h3 : ∑ p ∈ F, ‖Alg.coef p Y‖ * (Z * ρ ^ p.1) = Z * ∑ p ∈ F, ‖Alg.coef p Y‖ * wt ρ 0 p := by
        rw [Finset.mul_sum]
        refine Finset.sum_congr rfl fun p _ => ?_
        simp only [wt_apply, pow_zero, mul_one]; ring
      rw [h3]
      exact mul_le_mul_of_nonneg_left this hZ
    have h4 : ‖T (ω • (thetaX ρ).symm (0, 1))‖ ≤ ‖ω‖ * Z := by
      rw [map_smul, norm_smul]
      exact mul_le_mul_of_nonneg_left hω (norm_nonneg _)
    rw [hxn]
    calc _ ≤ _ := norm_add_le _ _
      _ ≤ Z * ‖Y‖ + ‖ω‖ * Z := add_le_add (h1.trans h2) h4
      _ = Z * (‖Y‖ + ‖ω‖) := by ring
  have htend : Tendsto xS atTop (𝓝 x) := by
    have hx : x = (thetaX ρ).symm (Y, ω) := by simp [hYdef, hωdef]
    rw [hx]
    have hS := hasSum_single_coef Y
    exact ((thetaX ρ).symm.continuous.tendsto _).comp (hS.prodMk_nhds (tendsto_const_nhds (x := ω)))
  have h3 : Tendsto (fun F => ‖T (xS F)‖) atTop (𝓝 ‖T x‖) :=
    (continuous_norm.tendsto _).comp ((T.continuous.tendsto _).comp htend)
  exact le_of_tendsto h3 (Eventually.of_forall hbound)


theorem blockOp_unit {δ : ℂ} {S : Finset Co} (hS : ∀ i ∈ S, OddCo i) (M : Co → Co → ℂ) {c : Co} (hc : c ∈ S) :
    blockOp δ S M (unitV (ρ := ρ) c) = ∑ i ∈ S, M i c • (unitV i : EOdd ρ) := by
  classical
  have h1 : ∀ i ∈ S, rowF (ρ := ρ) δ S M i (unitV (ρ := ρ) c) = M i c - if i = c then δ else 0 := fun i hi => by
    rw [rowF_apply]
    have : ∀ q ∈ S, (M i q - if i = q then δ else 0) * coordL q (unitV (ρ := ρ) c) =
        if q = c then (M i c - if i = c then δ else 0) else 0 := fun q hq => by
      rw [coordL_unitV (hS q hq) (hS c hc)]
      by_cases hqc : q = c
      · subst hqc; simp
      · simp [hqc]
    rw [Finset.sum_congr rfl this, Finset.sum_ite_eq' S c]
    simp [hc]
  rw [blockOp_apply]
  have h2 : ∑ i ∈ S, rowF δ S M i (unitV (ρ := ρ) c) • (unitV i : EOdd ρ) =
      ∑ i ∈ S, (M i c - if i = c then δ else 0) • (unitV i : EOdd ρ) := Finset.sum_congr rfl fun i hi => by rw [h1 i hi]
  rw [h2]
  simp only [sub_smul, Finset.sum_sub_distrib, ite_smul, zero_smul, Finset.sum_ite_eq', hc, ite_true]
  abel

theorem norm_blockOp_unit_le {δ : ℂ} {S : Finset Co} (hS : ∀ i ∈ S, OddCo i) (M : Co → Co → ℂ) {c : Co} (hc : c ∈ S) :
    ‖blockOp δ S M (unitV (ρ := ρ) c)‖ ≤ ∑ i ∈ S, ‖M i c‖ := by
  rw [blockOp_unit hS M hc]
  refine (norm_sum_le _ _).trans (Finset.sum_le_sum fun i hi => ?_)
  rw [norm_smul, norm_unitV (hS i hi), mul_one]


theorem XhPoly_unit_le {ϱ : ℝ} (hϱ : 1 < ϱ) {K : ℕ} {S : Finset Co} (hS : ∀ i ∈ S, OddCo i) {M : ℕ → Co → Co → ℂ}
    {nM : ℕ → ℝ} (hnM : ∀ k < K, ∀ c ∈ S, ∑ i ∈ S, ‖M k i c‖ ≤ nM k) {w : ℂ} (hw : w ∈ DSS.NKCheb.Ell ϱ) {c : Co} (hc : c ∈ S) :
    ‖XhPoly (ρ := ρ) K S M w ((unitV c : EOdd ρ) : XP ρ)‖ ≤ ∑ k ∈ Finset.range K, (ϱ ^ k + (ϱ ^ k)⁻¹) / 2 * nM k := by
  have hϱ0 : 0 < ϱ := by linarith
  unfold XhPoly
  rw [sum_apply]
  refine (norm_sum_le _ _).trans (Finset.sum_le_sum fun k hk => ?_)
  rw [smul_apply, norm_smul, blockOpX_coe]
  exact mul_le_mul (DSS.NKWideB.norm_T_le_ell hϱ hw k) ((norm_blockOp_unit_le hS _ hc).trans (hnM k (Finset.mem_range.1 hk) c hc))
    (norm_nonneg _) (by positivity)

theorem blockOpX_of_zero {δ : ℂ} {S : Finset Co} (M : Co → Co → ℂ) {v : XP ρ} (hv : ∀ q ∈ S, coordX q v = 0) :
    blockOpX δ S M v = δ • v := by
  rw [blockOpX_apply]
  have : ∀ i ∈ S, (∑ q ∈ S, (M i q - if i = q then δ else 0) * coordX (ρ := ρ) q v) = 0 := fun i _ =>
    Finset.sum_eq_zero fun q hq => by rw [hv q hq, mul_zero]
  rw [Finset.sum_eq_zero fun i hi => by rw [this i hi, zero_smul], add_zero]

theorem XhPoly_out {K : ℕ} (hK : 0 < K) {S : Finset Co} (M : ℕ → Co → Co → ℂ) {v : XP ρ} (hv : ∀ q ∈ S, coordX q v = 0) (w : ℂ) :
    XhPoly K S M w v = v := by
  unfold XhPoly
  rw [sum_apply]
  simp only [smul_apply, blockOpX_of_zero _ hv]
  rw [Finset.sum_eq_single 0]
  · simp [dl]
  · intro k _ hk; simp [dl, hk]
  · intro h; exact absurd (Finset.mem_range.2 hK) h


theorem norm_uXP (p : Idx) : ‖(thetaX ρ).symm (((Fin1.single p 1 : Fin1 (wt ρ 0)) : S ρ), 0)‖ = ρ ^ p.1 := by
  rw [norm_XP]
  simp only [ContinuousLinearEquiv.apply_symm_apply, norm_zero, add_zero, Alg.norm_ofFin, Fin1.norm_single, norm_one, one_mul,
    wt_apply, pow_zero, mul_one]

/-- **`hXO`: the norm of `X̂(s)` on the ellipse from the norms of the coefficients** (nk_box.py:125 `XO = max(1, Σ t_k ‖X_k‖)`,
`nX = max column sum`): if `Σ_{i∈T} |M k i c| ≤ nM k` for every column `c` of the block, then `‖X̂(s)‖ ≤ max(1, Σ_k t_k nM k)` on the ellipse. -/
theorem XhPoly_norm_le {ϱ : ℝ} (hϱ : 1 < ϱ) {K : ℕ} (hK : 0 < K) {T : Finset Co} (hS : ∀ i ∈ T, OddCo i) {M : ℕ → Co → Co → ℂ}
    {nM : ℕ → ℝ} (hnM : ∀ k < K, ∀ c ∈ T, ∑ i ∈ T, ‖M k i c‖ ≤ nM k) {w : ℂ} (hw : w ∈ DSS.NKCheb.Ell ϱ) :
    ‖XhPoly (ρ := ρ) K T M w‖ ≤ max 1 (∑ k ∈ Finset.range K, (ϱ ^ k + (ϱ ^ k)⁻¹) / 2 * nM k) := by
  have hρ : 0 < ρ := Fact.out
  have hZ : 0 ≤ max 1 (∑ k ∈ Finset.range K, (ϱ ^ k + (ϱ ^ k)⁻¹) / 2 * nM k) := (zero_le_one).trans (le_max_left _ _)
  refine opNorm_le_columns_XP _ hZ (fun p => ?_) ?_
  · by_cases hp : some p ∈ T
    · have hodd : ¬ Even p.2 := hS _ hp
      have hu := (thetaX_unitV_some (ρ := ρ) p).resolve_right hodd
      have hcol : (thetaX ρ).symm (((Fin1.single p 1 : Fin1 (wt ρ 0)) : S ρ), 0) =
          ((ρ ^ p.1 : ℝ) : ℂ) • ((unitV (some p) : EOdd ρ) : XP ρ) := by
        have h1 : ((unitV (some p) : EOdd ρ) : XP ρ) = (thetaX ρ).symm (((Fin1.single p (((ρ ^ p.1)⁻¹ : ℝ) : ℂ) : Fin1 (wt ρ 0)) : S ρ), 0) := by
          apply (thetaX ρ).injective
          rw [hu]; simp
        rw [h1, symm_single p (((ρ ^ p.1)⁻¹ : ℝ) : ℂ), smul_smul, ← Complex.ofReal_mul, mul_inv_cancel₀ (pow_pos hρ _).ne']
        simp
      rw [hcol, map_smul, norm_smul, Complex.norm_real, Real.norm_of_nonneg (pow_pos hρ _).le]
      calc ρ ^ p.1 * ‖XhPoly K T M w ((unitV (some p) : EOdd ρ) : XP ρ)‖ ≤ ρ ^ p.1 * ∑ k ∈ Finset.range K, (ϱ ^ k + (ϱ ^ k)⁻¹) / 2 * nM k :=
            mul_le_mul_of_nonneg_left (XhPoly_unit_le hϱ hS hnM hw hp) (pow_pos hρ _).le
        _ ≤ max 1 (∑ k ∈ Finset.range K, (ϱ ^ k + (ϱ ^ k)⁻¹) / 2 * nM k) * ρ ^ p.1 := by
            rw [mul_comm]; exact mul_le_mul_of_nonneg_right (le_max_right _ _) (pow_pos hρ _).le
    · have hz : ∀ q ∈ T, coordX q ((thetaX ρ).symm (((Fin1.single p 1 : Fin1 (wt ρ 0)) : S ρ), 0)) = 0 := by
        intro q hq
        cases q with
        | none => simp [coordX]
        | some r =>
          have hrp : r ≠ p := fun h => hp (h ▸ hq)
          simp [coordX, Fin1.cf_single, hrp]
      rw [XhPoly_out hK M hz, norm_uXP]
      exact le_mul_of_one_le_left (pow_pos hρ _).le (le_max_left _ _)
  · by_cases hp : none ∈ T
    · have : (thetaX ρ).symm ((0 : S ρ), (1 : ℂ)) = ((unitV (none : Co) : EOdd ρ) : XP ρ) := rfl
      rw [this]
      exact (XhPoly_unit_le hϱ hS hnM hw hp).trans (le_max_right _ _)
    · have hz : ∀ q ∈ T, coordX q ((thetaX ρ).symm ((0 : S ρ), (1 : ℂ))) = 0 := by
        intro q hq
        cases q with
        | none => exact absurd hq hp
        | some r => simp [coordX]
      rw [XhPoly_out hK M hz, norm_XP]
      simp

theorem XhPoly_unit_eq {K : ℕ} {T : Finset Co} (hT : ∀ i ∈ T, OddCo i) (M : ℕ → Co → Co → ℂ) (w : ℂ) {c : Co} (hc : c ∈ T) :
    XhPoly (ρ := ρ) K T M w ((unitV c : EOdd ρ) : XP ρ) =
      ∑ i ∈ T, (∑ k ∈ Finset.range K, (Polynomial.Chebyshev.T ℂ (k : ℤ)).eval w * M k i c) • ((unitV i : EOdd ρ) : XP ρ) := by
  unfold XhPoly
  rw [sum_apply]
  simp only [smul_apply, blockOpX_coe, blockOp_unit hT _ hc, Submodule.coe_sum, Submodule.coe_smul, Finset.smul_sum, smul_smul]
  rw [Finset.sum_comm]
  refine Finset.sum_congr rfl fun i _ => ?_
  rw [Finset.sum_smul]

/-- **A diagonal operator followed by `X̂(w)`**: if `D` multiplies the coefficient at `p` by `d p`, `|d p| ≤ XD` outside the block and
`|d p| · Σ_{i∈T} |Σ_k T_k(w) M_k(i, p)| ≤ XD` on it (the weighted column sums), then `‖X̂(w) (D f, 0)‖ ≤ XD ‖f‖`. -/
theorem XhPoly_diag_le {K : ℕ} (hK : 0 < K) {T : Finset Co} (hT : ∀ i ∈ T, OddCo i) (M : ℕ → Co → Co → ℂ) (w : ℂ)
    (D : S ρ →L[ℂ] S ρ) (d : Idx → ℂ) (hD : ∀ (f : S ρ) (p : Idx), Alg.coef p (D f) = d p * Alg.coef p f) {XD : ℝ}
    (hout : ∀ p : Idx, some p ∉ T → ‖d p‖ ≤ XD)
    (hin : ∀ p : Idx, some p ∈ T → ‖d p‖ * ∑ i ∈ T, ‖∑ k ∈ Finset.range K, (Polynomial.Chebyshev.T ℂ (k : ℤ)).eval w * M k i (some p)‖ ≤ XD)
    (hXD : 0 ≤ XD) (f : S ρ) : ‖XhPoly K T M w ((thetaX ρ).symm (D f, 0))‖ ≤ XD * ‖f‖ := by
  have hρ : 0 < ρ := Fact.out
  let AX : XP ρ →L[ℂ] XP ρ := ((thetaX ρ).symm : S ρ × ℂ →L[ℂ] XP ρ).comp
    ((D.prodMap (0 : ℂ →L[ℂ] ℂ)).comp (thetaX ρ : XP ρ →L[ℂ] S ρ × ℂ))
  have hAX : ∀ v : XP ρ, AX v = (thetaX ρ).symm (D (thetaX ρ v).1, 0) := fun v => by simp [AX]; rfl
  have hnorm : ‖XhPoly K T M w ∘L AX‖ ≤ XD := by
    refine opNorm_le_columns_XP _ hXD (fun p => ?_) ?_
    · have hcol : AX ((thetaX ρ).symm (((Fin1.single p 1 : Fin1 (wt ρ 0)) : S ρ), 0)) =
          d p • (thetaX ρ).symm (((Fin1.single p 1 : Fin1 (wt ρ 0)) : S ρ), 0) := by
        rw [hAX]
        simp only [ContinuousLinearEquiv.apply_symm_apply]
        rw [← map_smul]
        congr 1
        refine Prod.ext ?_ (by simp)
        refine Alg.ext_coef fun q => ?_
        simp only [hD, Prod.smul_fst, map_smul, smul_eq_mul]
        simp only [Alg.coef_coe, Fin1.cf_single, Finsupp.single_apply]
        by_cases hq : p = q
        · subst hq; simp
        · simp [hq]
      simp only [ContinuousLinearMap.comp_apply]
      rw [hcol, map_smul, norm_smul]
      by_cases hp : some p ∈ T
      · have hodd : ¬ Even p.2 := hT _ hp
        have hu := (thetaX_unitV_some (ρ := ρ) p).resolve_right hodd
        have hcol2 : (thetaX ρ).symm (((Fin1.single p 1 : Fin1 (wt ρ 0)) : S ρ), 0) =
            ((ρ ^ p.1 : ℝ) : ℂ) • ((unitV (some p) : EOdd ρ) : XP ρ) := by
          have h1 : ((unitV (some p) : EOdd ρ) : XP ρ) = (thetaX ρ).symm (((Fin1.single p (((ρ ^ p.1)⁻¹ : ℝ) : ℂ) : Fin1 (wt ρ 0)) : S ρ), 0) := by
            apply (thetaX ρ).injective
            rw [hu]; simp
          rw [h1, symm_single p (((ρ ^ p.1)⁻¹ : ℝ) : ℂ), smul_smul, ← Complex.ofReal_mul, mul_inv_cancel₀ (pow_pos hρ _).ne']
          simp
        rw [hcol2, map_smul, norm_smul, Complex.norm_real, Real.norm_of_nonneg (pow_pos hρ _).le, XhPoly_unit_eq hT M w hp]
        have h3 : ‖∑ i ∈ T, (∑ k ∈ Finset.range K, (Polynomial.Chebyshev.T ℂ (k : ℤ)).eval w * M k i (some p)) • ((unitV i : EOdd ρ) : XP ρ)‖ ≤
            ∑ i ∈ T, ‖∑ k ∈ Finset.range K, (Polynomial.Chebyshev.T ℂ (k : ℤ)).eval w * M k i (some p)‖ := by
          refine (norm_sum_le _ _).trans (Finset.sum_le_sum fun i hi => ?_)
          rw [norm_smul]
          have : ‖((unitV i : EOdd ρ) : XP ρ)‖ = 1 := norm_unitV (hT i hi)
          rw [this, mul_one]
        calc ‖d p‖ * (ρ ^ p.1 * ‖∑ i ∈ T, (∑ k ∈ Finset.range K, (Polynomial.Chebyshev.T ℂ (k : ℤ)).eval w * M k i (some p)) • ((unitV i : EOdd ρ) : XP ρ)‖)
            ≤ ‖d p‖ * (ρ ^ p.1 * ∑ i ∈ T, ‖∑ k ∈ Finset.range K, (Polynomial.Chebyshev.T ℂ (k : ℤ)).eval w * M k i (some p)‖) :=
              mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_left h3 (pow_pos hρ _).le) (norm_nonneg _)
          _ = ρ ^ p.1 * (‖d p‖ * ∑ i ∈ T, ‖∑ k ∈ Finset.range K, (Polynomial.Chebyshev.T ℂ (k : ℤ)).eval w * M k i (some p)‖) := by ring
          _ ≤ ρ ^ p.1 * XD := mul_le_mul_of_nonneg_left (hin p hp) (pow_pos hρ _).le
          _ = XD * ρ ^ p.1 := mul_comm _ _
      · have hz : ∀ q ∈ T, coordX q ((thetaX ρ).symm (((Fin1.single p 1 : Fin1 (wt ρ 0)) : S ρ), 0)) = 0 := by
          intro q hq
          cases q with
          | none => simp [coordX]
          | some r =>
            have hrp : r ≠ p := fun h => hp (h ▸ hq)
            simp [coordX, Fin1.cf_single, hrp]
        rw [XhPoly_out hK M hz, norm_uXP]
        exact mul_le_mul_of_nonneg_right (hout p hp) (pow_pos hρ _).le
    · simp only [ContinuousLinearMap.comp_apply]
      rw [hAX]
      simp only [ContinuousLinearEquiv.apply_symm_apply, map_zero]
      rw [show ((0 : S ρ), (0 : ℂ)) = 0 from rfl, map_zero, map_zero, norm_zero]
      exact hXD
  have h2 := (XhPoly K T M w ∘L AX).le_opNorm ((thetaX ρ).symm (f, 0))
  have h3 : (XhPoly K T M w ∘L AX) ((thetaX ρ).symm (f, 0)) = XhPoly K T M w ((thetaX ρ).symm (D f, 0)) := by
    simp only [ContinuousLinearMap.comp_apply, hAX, ContinuousLinearEquiv.apply_symm_apply]
  have h4 : ‖(thetaX ρ).symm (f, 0)‖ = ‖f‖ := by rw [norm_XP]; simp
  rw [h3, h4] at h2
  exact h2.trans (mul_le_mul_of_nonneg_right hnorm (norm_nonneg _))


/-- **`|a_p| ≤ 1 + e` for every harmonic** (even ones included; at `(0, 0)` it is an equality). -/
theorem norm_a_le_one_add {e : ℝ} (he : 0 ≤ e) (ω : ℝ) (p : Idx) :
    ‖(1 + (e : ℂ) * (2 * p.1 + 1)) / ((2 * p.1 + 1 : ℂ) + Complex.I * p.2 * (ω : ℂ))‖ ≤ 1 + e := by
  have hj : (1 : ℝ) ≤ 2 * (p.1 : ℝ) + 1 := by have : (0 : ℝ) ≤ p.1 := Nat.cast_nonneg _; linarith
  have hnum : ‖(1 + (e : ℂ) * (2 * p.1 + 1))‖ = 1 + e * (2 * p.1 + 1) := by
    have : (1 + (e : ℂ) * (2 * p.1 + 1)) = ((1 + e * (2 * p.1 + 1) : ℝ) : ℂ) := by push_cast; ring
    rw [this, Complex.norm_real, Real.norm_of_nonneg (by positivity)]
  have hden : 2 * (p.1 : ℝ) + 1 ≤ ‖((2 * p.1 + 1 : ℂ) + Complex.I * p.2 * (ω : ℂ))‖ := by
    have := Complex.abs_re_le_norm ((2 * p.1 + 1 : ℂ) + Complex.I * p.2 * (ω : ℂ))
    have hre : ((2 * p.1 + 1 : ℂ) + Complex.I * p.2 * (ω : ℂ)).re = 2 * (p.1 : ℝ) + 1 := by simp
    rw [hre, abs_of_nonneg (by linarith)] at this
    exact this
  rw [norm_div, hnum, div_le_iff₀ (lt_of_lt_of_le (by linarith) hden)]
  have h1 : (1 + e * (2 * p.1 + 1)) ≤ (1 + e) * (2 * p.1 + 1) := by nlinarith [mul_nonneg he (show (0 : ℝ) ≤ 2 * p.1 by linarith)]
  exact h1.trans (mul_le_mul_of_nonneg_left hden (by linarith))

/-- **`hXA` from the weighted column sums**: for a real `e ≥ 0` and real `ω ≠ 0`, `‖X̂(w)(A f, 0)‖ ≤ XA ‖f‖` for every `f ∈ S ρ` if
`XA ≥ 1 + e` (the harmonics outside the block, even ones included) and `|a_p| · Σ_i |Σ_k T_k(w) M_k(i, p)| ≤ XA` on the block (the
program's `max(wt · ar)`, nk_point.py:324). -/
theorem hXA_of_cols {K : ℕ} (hK : 0 < K) {T : Finset Co} (hT : ∀ i ∈ T, OddCo i) (M : ℕ → Co → Co → ℂ) (w : ℂ) {e : ℝ} (he : 0 ≤ e)
    {ω : ℝ} (hω : ω ≠ 0) {XA : ℝ} (h1e : 1 + e ≤ XA)
    (hin : ∀ p : Idx, some p ∈ T → ‖(1 + (e : ℂ) * (2 * p.1 + 1)) / ((2 * p.1 + 1 : ℂ) + Complex.I * p.2 * (ω : ℂ))‖ *
      ∑ i ∈ T, ‖∑ k ∈ Finset.range K, (Polynomial.Chebyshev.T ℂ (k : ℤ)).eval w * M k i (some p)‖ ≤ XA) (f : S ρ) :
    ‖XhPoly K T M w ((thetaX ρ).symm (Aop ρ 0 e (ω : ℂ) f, 0))‖ ≤ XA * ‖f‖ :=
  XhPoly_diag_le hK hT M w (Aop ρ 0 e (ω : ℂ)) (fun p => (1 + (e : ℂ) * (2 * p.1 + 1)) / ((2 * p.1 + 1 : ℂ) + Complex.I * p.2 * (ω : ℂ)))
    (fun f p => by simpa using coef_Aop (ρ := ρ) 0 e (ω : ℂ) (by simpa using hω) f p.1 p.2)
    (fun p _ => (norm_a_le_one_add he ω p).trans h1e) hin (by linarith) f


theorem mult_A (e : ℝ) (ω : ℂ) (hω : ω.re ≠ 0) (p : Idx) :
    ((nuB e * rr aA ω) p : ℂ) = (1 + (e : ℂ) * (2 * p.1 + 1)) / ((2 * p.1 + 1 : ℂ) + Complex.I * p.2 * ω) := by
  rw [BoundedContinuousFunction.coe_mul, Pi.mul_apply, nuB_apply, rr_apply aA aA_nonneg ω hω]
  unfold rrf aA
  have hj : (0 : ℝ) < 2 * (p.1 : ℝ) + 1 := by positivity
  push_cast
  have hj' : (2 * (p.1 : ℂ) + 1) ≠ 0 := by exact_mod_cast hj.ne'
  by_cases hd : (2 * (p.1 : ℂ) + 1 + Complex.I * (p.2 : ℂ) * ω) = 0
  · simp [hd]
  · field_simp

/-- **`hXAd` from the same column sums**: `∂_ω a_p = −a_p · iμ/(2j+1+iμω)` has modulus at most `|a_p|/|ω|`, so `XAd = XA/|ω|` serves. -/
theorem hXAd_of_cols {K : ℕ} (hK : 0 < K) {T : Finset Co} (hT : ∀ i ∈ T, OddCo i) (M : ℕ → Co → Co → ℂ) (w : ℂ) {e : ℝ} (he : 0 ≤ e)
    {ω : ℝ} (hω : ω ≠ 0) {XA XAd : ℝ} (h1e : 1 + e ≤ XA) (hXAd : XA / |ω| ≤ XAd)
    (hin : ∀ p : Idx, some p ∈ T → ‖(1 + (e : ℂ) * (2 * p.1 + 1)) / ((2 * p.1 + 1 : ℂ) + Complex.I * p.2 * (ω : ℂ))‖ *
      ∑ i ∈ T, ‖∑ k ∈ Finset.range K, (Polynomial.Chebyshev.T ℂ (k : ℤ)).eval w * M k i (some p)‖ ≤ XA) (f : S ρ) :
    ‖XhPoly K T M w ((thetaX ρ).symm (Ader ρ e (ω : ℂ) f, 0))‖ ≤ XAd * ‖f‖ := by
  have hre : (ω : ℂ).re ≠ 0 := by simpa using hω
  have hωp : 0 < |ω| := abs_pos.2 hω
  have hgg : ∀ p : Idx, ‖gg aA (ω : ℂ) p‖ ≤ 1 / |ω| := fun p => by
    rw [gg_apply aA aA_nonneg _ hre]
    simpa using norm_ggf_le aA aA_nonneg (ω : ℂ) hre p
  have hd : ∀ p : Idx, ‖(nuB e * rr aA (ω : ℂ)) p * (-(gg aA (ω : ℂ) p))‖ =
      ‖(1 + (e : ℂ) * (2 * p.1 + 1)) / ((2 * p.1 + 1 : ℂ) + Complex.I * p.2 * (ω : ℂ))‖ * ‖gg aA (ω : ℂ) p‖ := fun p => by
    rw [norm_mul, norm_neg, mult_A e _ hre]
  have hXA0 : 0 ≤ XA := by linarith
  refine XhPoly_diag_le hK hT M w (Ader ρ e (ω : ℂ)) (fun p => (nuB e * rr aA (ω : ℂ)) p * (-(gg aA (ω : ℂ) p)))
    (fun f p => ?_) (fun p _ => ?_) (fun p hp => ?_) ((div_nonneg hXA0 hωp.le).trans hXAd) f
  · unfold Ader
    rw [coef_diagA]
    simp only [BoundedContinuousFunction.coe_mul, BoundedContinuousFunction.coe_neg, Pi.mul_apply, Pi.neg_apply]
    ring
  · rw [hd p]
    calc _ ≤ (1 + e) * (1 / |ω|) := mul_le_mul (norm_a_le_one_add he ω p) (hgg p) (norm_nonneg _) (by linarith)
      _ = (1 + e) / |ω| := by ring
      _ ≤ XA / |ω| := div_le_div_of_nonneg_right h1e hωp.le
      _ ≤ XAd := hXAd
  · rw [hd p]
    calc _ ≤ ‖(1 + (e : ℂ) * (2 * p.1 + 1)) / ((2 * p.1 + 1 : ℂ) + Complex.I * p.2 * (ω : ℂ))‖ * (1 / |ω|) *
          ∑ i ∈ T, ‖∑ k ∈ Finset.range K, (Polynomial.Chebyshev.T ℂ (k : ℤ)).eval w * M k i (some p)‖ :=
          mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_left (hgg p) (norm_nonneg _)) (Finset.sum_nonneg fun _ _ => norm_nonneg _)
      _ = (‖(1 + (e : ℂ) * (2 * p.1 + 1)) / ((2 * p.1 + 1 : ℂ) + Complex.I * p.2 * (ω : ℂ))‖ *
          ∑ i ∈ T, ‖∑ k ∈ Finset.range K, (Polynomial.Chebyshev.T ℂ (k : ℤ)).eval w * M k i (some p)‖) / |ω| := by ring
      _ ≤ XA / |ω| := div_le_div_of_nonneg_right (hin p hp) hωp.le
      _ ≤ XAd := hXAd

end DSS.NKBindNorm
