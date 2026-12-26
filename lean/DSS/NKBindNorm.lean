import DSS.NKBindForm
import DSS.NKWideB


/-!
# The norm of `X̂(s)` on the ellipse from the stored matrices (proof/A_all.md §7 "|X′| ≤ max(1, Σ‖X_k‖ t_k)"; nk_box.py:125 `XO`; #1329, leanbind)

`opNorm_le_columns_XP`: the columns lemma on all of `XP ρ` (every harmonic). `blockOp_unit`: `X_k` on the unit vector at `c` of the block is
`Σ_i M_{k,i,c} u_i` (the identity part cancels). `XhPoly_norm_le`: if `Σ_{i∈S} |M_k(i, c)| ≤ nM_k` for every column `c` of the block, then
`‖X̂(s)‖ ≤ max(1, Σ_k t_k nM_k)` on the ellipse, `t_k = (ϱ^k + ϱ^{-k})/2` (`hXO` of `B_colY`, `fcol_bound_om`; `nM` the program's `nX`).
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
          simp [coordX, Fin1.cf_single, Finsupp.single_apply, hrp]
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
end DSS.NKBindNorm
