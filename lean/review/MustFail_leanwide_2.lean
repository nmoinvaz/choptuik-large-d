import DSS.NKWideWeights
import DSS.NKWideColumn
import DSS.NKWideDelta
import DSS.NKWideBound
import DSS.NKWideRefl
import DSS.NKWideContr
import DSS.NKWideTau
import DSS.NKWideTau2
import DSS.NKWideTau3
import DSS.NKWideTau4
import DSS.NKWideTau5
import DSS.NKWideTau6
import DSS.NKWideB
import DSS.NKWideOm
import DSS.NKWideTauOm
import DSS.NKWideTauNum

/-!
#1329 (leanwide, proof/FORMAL.md rows 82 to 84): for every theorem of `DSS/NKWideBound.lean`, `DSS/NKWideRefl.lean`, `DSS/NKWideContr.lean`, a copy `wrong_<name>` whose
conclusion `P` is replaced by `¬ P`, under the proof script of the true theorem. This file must NOT compile.
From `lean/`:

    lake env lean review/MustFail_leanwide_2.lean     -- exit 1, with 72 errors

Made by `review/make_mustfail_leanwide.py` from the sources.
-/

-- NKWideBound
set_option linter.unusedSectionVars false
namespace DSS.NKWideBound
open DSS.NKAlgebra DSS.NKHigh DSS.NKWide DSS.NKWideColumn DSS.NKWideDelta Filter Topology
variable {ρ : ℝ} [Fact (0 < ρ)]
theorem wrong_mem_blockF {J M : ℕ} {p : Idx} : ¬ (p ∈ blockF J M ↔ p.1 ≤ J ∧ |p.2| ≤ M) := by
  unfold blockF
  simp only [Finset.mem_product, Finset.mem_range, Finset.mem_Icc, abs_le]
  constructor
  · rintro ⟨h1, h2, h3⟩; exact ⟨by omega, by omega, h3⟩
  · rintro ⟨h1, h2, h3⟩; exact ⟨by omega, h2, h3⟩
theorem wrong_omegaXw_nonneg (hρ : 0 ≤ ρ) (J M : ℕ) {wX : Idx → ℝ} (hw : ∀ p, 0 ≤ wX p) (p : Idx) : ¬ (0 ≤ omegaXw ρ J M wX p) := by
  unfold omegaXw; split_ifs
  · exact mul_nonneg (hw p) (pow_nonneg hρ _)
  · exact pow_nonneg hρ _
theorem wrong_normX_le (J M : ℕ) (X : EOdd ρ →L[ℂ] EOdd ρ) {wX : Idx → ℝ} (hw : ∀ p, 0 ≤ wX p)
    (hXout : ∀ v : EOdd ρ, (∀ p ∈ blockF J M, Alg.coef p (thetaX ρ (v : XP ρ)).1 = 0) → (thetaX ρ (v : XP ρ)).2 = 0 → X v = v)
    (hXin : ∀ (p : Idx) (hp : ¬ Even p.2), p ∈ blockF J M → ‖X (colY p hp)‖ ≤ wX p * ρ ^ p.1)
    (t : EOdd ρ) (ht2 : (thetaX ρ (t : XP ρ)).2 = 0) {C : ℝ} (hC : Bd (omegaXw ρ J M wX) C (thetaX ρ (t : XP ρ)).1) : ¬ (‖X t‖ ≤ C) := by
  classical
  have hρ : 0 < ρ := Fact.out
  set τ := (thetaX ρ (t : XP ρ)).1 with hτ
  set B := blockF J M with hB
  have hodd : ∀ p : Idx, Even p.2 → Alg.coef p τ = 0 := fun p hp => t.2 p.1 p.2 hp
  set tin : EOdd ρ := ∑ p ∈ B, Alg.coef p τ • colY' p with htin
  have hcoe : ((tin : EOdd ρ) : XP ρ) = (thetaX ρ).symm (trunc B τ, 0) := by
    simp only [htin, Submodule.coe_sum]
    rw [Finset.sum_congr rfl fun p _ => coe_colY' p (Alg.coef p τ) (hodd p)]
    rw [← map_sum]
    congr 1
    ext <;> simp [trunc, Prod.fst_sum, Prod.snd_sum]
  have hxt : (t : XP ρ) = (thetaX ρ).symm (τ, 0) := by
    rw [hτ, ← ht2]; simp
  set tout : EOdd ρ := t - tin with htout
  have hθout : thetaX ρ (tout : XP ρ) = (τ - trunc B τ, 0) := by
    have : (tout : XP ρ) = (t : XP ρ) - (tin : XP ρ) := rfl
    rw [this, hcoe, hxt, ← map_sub]
    simp
  have hXt : X tout = tout := by
    refine hXout tout (fun p hp => ?_) (by rw [hθout])
    rw [hθout]
    simp only [map_sub, coef_trunc, hp, ite_true, sub_self]
  have hXtin : ‖X tin‖ ≤ ∑ p ∈ B, ‖Alg.coef p τ‖ * (wX p * ρ ^ p.1) := by
    simp only [htin, map_sum, map_smul]
    refine (norm_sum_le _ _).trans (Finset.sum_le_sum fun p hp => ?_)
    rw [norm_smul]
    refine mul_le_mul_of_nonneg_left ?_ (norm_nonneg _)
    unfold colY'
    by_cases h : Even p.2
    · simp [h]; exact mul_nonneg (hw p) (pow_nonneg hρ.le _)
    · simp only [h, not_false_eq_true, ↓reduceDIte]; exact hXin p h hp
  have hnout : ‖tout‖ ≤ C - ∑ p ∈ B, ‖Alg.coef p τ‖ * (wX p * ρ ^ p.1) := by
    have h1 : ‖tout‖ = ‖τ - trunc B τ‖ := by
      have : ‖tout‖ = ‖(tout : XP ρ)‖ := rfl
      rw [this, norm_XP, hθout]; simp
    rw [h1, ← bd_wt_iff]
    intro F
    have hsplit : ∑ p ∈ F, ‖Alg.coef p (τ - trunc B τ)‖ * ρ ^ p.1 =
        ∑ p ∈ F.filter (· ∉ B), ‖Alg.coef p τ‖ * ρ ^ p.1 := by
      rw [Finset.sum_filter]
      refine Finset.sum_congr rfl fun p _ => ?_
      by_cases hp : p ∈ B
      · simp [hp, coef_trunc]
      · simp [hp, coef_trunc]
    rw [hsplit]
    have hbig := hC (F ∪ B)
    have hdecomp : ∑ p ∈ F ∪ B, ‖Alg.coef p τ‖ * omegaXw ρ J M wX p =
        ∑ p ∈ (F ∪ B).filter (· ∈ B), ‖Alg.coef p τ‖ * omegaXw ρ J M wX p +
          ∑ p ∈ (F ∪ B).filter (· ∉ B), ‖Alg.coef p τ‖ * omegaXw ρ J M wX p :=
      (Finset.sum_filter_add_sum_filter_not _ _ _).symm
    have hin : (F ∪ B).filter (· ∈ B) = B := by
      ext p; simp only [Finset.mem_filter, Finset.mem_union]; tauto
    have hsB : ∑ p ∈ B, ‖Alg.coef p τ‖ * omegaXw ρ J M wX p = ∑ p ∈ B, ‖Alg.coef p τ‖ * (wX p * ρ ^ p.1) := by
      refine Finset.sum_congr rfl fun p hp => ?_
      have hp' : p ∈ blockF J M := hp
      simp [omegaXw, hp']
    have hout : ∑ p ∈ (F ∪ B).filter (· ∉ B), ‖Alg.coef p τ‖ * omegaXw ρ J M wX p =
        ∑ p ∈ (F ∪ B).filter (· ∉ B), ‖Alg.coef p τ‖ * ρ ^ p.1 := by
      refine Finset.sum_congr rfl fun p hp => ?_
      have hp' : p ∉ blockF J M := (Finset.mem_filter.1 hp).2
      simp [omegaXw, hp']
    have hsub : ∑ p ∈ F.filter (· ∉ B), ‖Alg.coef p τ‖ * ρ ^ p.1 ≤ ∑ p ∈ (F ∪ B).filter (· ∉ B), ‖Alg.coef p τ‖ * ρ ^ p.1 :=
      Finset.sum_le_sum_of_subset_of_nonneg (Finset.filter_subset_filter _ Finset.subset_union_left)
        (fun p _ _ => mul_nonneg (norm_nonneg _) (pow_nonneg hρ.le _))
    rw [hdecomp, hin, hsB, hout] at hbig
    linarith
  have hXe : X t = X tout + X tin := by
    rw [← map_add]; congr 1; rw [htout]; abel
  have hnt : ‖tout‖ = ‖X tout‖ := by rw [hXt]
  calc ‖X t‖ = ‖X tout + X tin‖ := by rw [hXe]
    _ ≤ ‖X tout‖ + ‖X tin‖ := norm_add_le _ _
    _ ≤ (C - ∑ p ∈ B, ‖Alg.coef p τ‖ * (wX p * ρ ^ p.1)) + ∑ p ∈ B, ‖Alg.coef p τ‖ * (wX p * ρ ^ p.1) := by
        rw [← hnt]; exact add_le_add hnout hXtin
    _ = C := by ring
section Column
open DSS.NKConcrete
theorem wrong_column_eq (hp : ∀ e, ParityPres ρ e) {P : Set ℝ} {e : ℝ} {x : EOdd ρ} {E₀ : S ρ} {ε : ℝ} {q : NNReal}
    (hF : FieldContrE P e (thetaX ρ (x : XP ρ)) E₀ ε q) (X : EOdd ρ →L[ℂ] EOdd ρ) (k : EOdd ρ)
    (hk2 : (thetaX ρ (k : XP ρ)).2 = 0) (hXk : X k = k)
    (hc0 : Alg.coef ((0 : ℕ), (1 : ℤ)) (thetaX ρ (k : XP ρ)).1 + Alg.coef ((0 : ℕ), (-1 : ℤ)) (thetaX ρ (k : XP ρ)).1 = 0) : ¬ (∃ (dE : S ρ × ℂ →L[ℂ] S ρ) (t : EOdd ρ), HasFDerivAt (fun y : S ρ × ℂ => Efix ρ e y.2 y.1) dE (thetaX ρ (x : XP ρ)) ∧
      (∀ k', dE k' - fderiv ℂ (PhiJ ρ e) (E₀, thetaX ρ (x : XP ρ)) (dE k', 0) =
        fderiv ℂ (PhiJ ρ e) (E₀, thetaX ρ (x : XP ρ)) (0, k')) ∧
      (ContinuousLinearMap.id ℂ (EOdd ρ) - X ∘L dFodd hp e x) k = X t ∧
      thetaX ρ (t : XP ρ) = (Aop ρ 0 e (thetaX ρ (x : XP ρ)).2
        (deltaG (thetaX ρ (x : XP ρ)).2 (thetaX ρ (x : XP ρ)).1 E₀ (thetaX ρ (k : XP ρ)).1 (dE (thetaX ρ (k : XP ρ)))), 0)) := by
  set θx := thetaX ρ (x : XP ρ) with hθx
  set kθ := thetaX ρ (k : XP ρ) with hkθ
  obtain ⟨L, dE, hL, hdE, hLeq, hLf⟩ := hasFDerivAt_Fmap hF.toFieldContr
  have hLk : L kθ = (kθ.1 - Aop ρ 0 e θx.2 (deltaG θx.2 θx.1 E₀ kθ.1 (dE kθ)),
      Alg.coef ((0 : ℕ), (1 : ℤ)) kθ.1 + Alg.coef ((0 : ℕ), (-1 : ℤ)) kθ.1) := by
    rw [hLf, dFgen_eq e θx E₀ dE kθ hk2]
  set r := dFodd hp e x k with hr
  have hθr : thetaX ρ (r : XP ρ) = L kθ := by
    have := coe_dFodd hp hL k
    rw [hr, this]; simp
    rfl
  set t : EOdd ρ := k - r with ht
  have hθt : thetaX ρ (t : XP ρ) = (Aop ρ 0 e θx.2 (deltaG θx.2 θx.1 E₀ kθ.1 (dE kθ)), 0) := by
    have : (t : XP ρ) = (k : XP ρ) - (r : XP ρ) := rfl
    rw [this, map_sub, hθr, hLk, hc0]
    refine Prod.ext ?_ ?_
    · simp only [Prod.fst_sub]; exact sub_sub_cancel _ _
    · simp only [Prod.snd_sub]; rw [hk2]; simp
  refine ⟨dE, t, hdE, hLeq, ?_, hθt⟩
  have hcol : (ContinuousLinearMap.id ℂ (EOdd ρ) - X ∘L dFodd hp e x) k = k - X r := rfl
  have : r = k - t := by rw [ht]; abel
  rw [hcol, this, map_sub, hXk]; abel
end Column
section Pointwise
open scoped Classical
theorem wrong_N0w_nonneg (hρ : 0 ≤ ρ) (ω : ℝ) (kk μ₀) (p : Idx) : ¬ (0 ≤ N0w ρ ω kk μ₀ p) := by
  unfold N0w; split_ifs
  · exact div_nonneg (pow_nonneg hρ _) (dn_pos _ _ _).le
  · exact le_rfl
theorem wrong_Newe_nonneg (hρ : 0 ≤ ρ) {e : ℝ} (he : 0 ≤ e) (ω : ℝ) (kk μ₀) (p : Idx) : ¬ (0 ≤ Newe ρ ω e kk μ₀ p) := by
  unfold Newe; split_ifs
  · have := dn_pos p.1 p.2 ω
    positivity
  · exact le_rfl
theorem wrong_Few_nonneg (hρ : 0 ≤ ρ) {Af : ℝ} (hA : 0 ≤ Af) (kk μ₀) (p : Idx) : ¬ (0 ≤ Few ρ Af kk μ₀ p) := by
  unfold Few; split_ifs
  · exact le_rfl
  · exact mul_nonneg hA (pow_nonneg hρ _)
theorem wrong_Lw_nonneg (hρ : 0 ≤ ρ) {aw : ℝ} (ha : 0 ≤ aw) (J m : ℕ) (p : Idx) : ¬ (0 ≤ Lw ρ J m aw p) := by
  unfold Lw; split_ifs
  · exact mul_nonneg ha (pow_nonneg hρ _)
  · exact le_rfl
theorem wrong_near_abs {kk M₂ : ℕ} {μ₀ : ℤ} (hμ : M₂ + 2 ≤ μ₀.natAbs) {p : Idx} (hp : IsNear kk μ₀ p) : ¬ (((M₂ + 2 - kk : ℕ) : ℝ) ≤ |(p.2 : ℝ)|) := by
  have h1 : ((M₂ + 2 : ℕ) : ℝ) ≤ |(μ₀ : ℝ)| := by
    have : ((μ₀.natAbs : ℕ) : ℝ) = |(μ₀ : ℝ)| := by
      rw [Nat.cast_natAbs]; simp
    rw [← this]; exact_mod_cast hμ
  have h2 : |(μ₀ : ℝ)| ≤ |(p.2 : ℝ)| + |(p.2 : ℝ) - μ₀| := by
    have := abs_sub_abs_le_abs_sub (μ₀ : ℝ) (p.2 : ℝ)
    have h3 : |(p.2 : ℝ) - μ₀| = |(μ₀ : ℝ) - p.2| := abs_sub_comm _ _
    linarith
  unfold IsNear at hp
  by_cases hk : kk ≤ M₂ + 2
  · rw [Nat.cast_sub hk]; push_cast at h1 ⊢; linarith
  · have : (M₂ + 2 - kk : ℕ) = 0 := by omega
    rw [this]; simp
theorem wrong_dn_ge_xx {kk M₂ : ℕ} {μ₀ : ℤ} (hμ : M₂ + 2 ≤ μ₀.natAbs) {ω wf : ℝ} (hwf0 : 0 ≤ wf) (hwf : wf ≤ |ω|) {p : Idx}
    (hp : IsNear kk μ₀ p) : ¬ (((M₂ + 2 - kk : ℕ) : ℝ) * wf ≤ dn p.1 p.2 ω) := by
  have h1 := near_abs hμ hp
  have h2 : ((M₂ + 2 - kk : ℕ) : ℝ) * wf ≤ |(p.2 : ℝ) * ω| := by
    rw [abs_mul]
    exact mul_le_mul h1 hwf hwf0 (abs_nonneg _)
  unfold dn
  refine le_trans h2 ?_
  rw [← Real.sqrt_sq_eq_abs]
  exact Real.sqrt_le_sqrt (by nlinarith [sq_nonneg (2 * (p.1 : ℝ) + 1)])
theorem wrong_Afc_nonneg {wf ef : ℝ} (hef : 0 ≤ ef) : ¬ (0 ≤ Afc wf ef) := by
  unfold Afc
  have : 0 ≤ 1 / Real.sqrt (1 + wf ^ 2) := by positivity
  linarith
theorem wrong_norm_a_le_Af {e ef wf ω : ℝ} (he0 : 0 ≤ e) (hef : e ≤ ef) (hwf0 : 0 ≤ wf) (hwf : wf ≤ |ω|) {p : Idx}
    (hp : ¬ Even p.2) : ¬ (1 / dn p.1 p.2 ω + e * ((2 * (p.1 : ℝ) + 1) / dn p.1 p.2 ω) ≤ Afc wf ef) := by
  have hdn := dn_pos p.1 p.2 ω
  have hν : (1 : ℝ) ≤ |(p.2 : ℝ)| := by
    have : p.2 ≠ 0 := fun h => hp (by rw [h]; exact ⟨0, by simp⟩)
    have h1 : (1 : ℤ) ≤ |p.2| := Int.one_le_abs this
    have : (1 : ℝ) ≤ ((|p.2| : ℤ) : ℝ) := by exact_mod_cast h1
    simpa using this
  have hwa : wf ≤ |(p.2 : ℝ) * ω| := by
    rw [abs_mul]; nlinarith [abs_nonneg ω]
  have h1 := dn_ge_a (j := p.1) (ν := p.2) hwf0 hwa
  have h2 : Real.sqrt (1 + wf ^ 2) ≤ dn p.1 p.2 ω := by
    refine le_trans (Real.sqrt_le_sqrt ?_) h1
    have : (1 : ℝ) ≤ (2 * (p.1 : ℝ) + 1) ^ 2 := by nlinarith [(Nat.cast_nonneg p.1 : (0 : ℝ) ≤ p.1)]
    linarith
  have h3 : 2 * (p.1 : ℝ) + 1 ≤ dn p.1 p.2 ω := by
    unfold dn
    refine Real.le_sqrt_of_sq_le ?_
    nlinarith [sq_nonneg ((p.2 : ℝ) * ω)]
  have hs : 0 < Real.sqrt (1 + wf ^ 2) := Real.sqrt_pos.2 (by positivity)
  have e1 : 1 / dn p.1 p.2 ω ≤ 1 / Real.sqrt (1 + wf ^ 2) := one_div_le_one_div_of_le hs h2
  have e2 : (2 * (p.1 : ℝ) + 1) / dn p.1 p.2 ω ≤ 1 := by
    rw [div_le_one hdn]; exact h3
  have e3 : e * ((2 * (p.1 : ℝ) + 1) / dn p.1 p.2 ω) ≤ ef := by
    calc _ ≤ e * 1 := mul_le_mul_of_nonneg_left e2 he0
      _ ≤ ef := by linarith
  unfold Afc; linarith
theorem wrong_weight_decomp {J M M₂ kk : ℕ} (hkM : kk + M ≤ M₂ + 1) {μ₀ : ℤ} (hμ : M₂ + 2 ≤ μ₀.natAbs) {ρ e ef wf ω : ℝ} (hρ : 0 < ρ)
    (he0 : 0 ≤ e) (hef : e ≤ ef) (hwf0 : 0 ≤ wf) (hwf : wf ≤ |ω|) {wX : Idx → ℝ} {aw : ℕ → ℝ}
    (haw : ∀ p ∈ blockF J M, ¬ Even p.2 →
      wX p * (1 / dn p.1 p.2 ω + e * ((2 * (p.1 : ℝ) + 1) / dn p.1 p.2 ω)) ≤ aw p.2.natAbs)
    (haw0 : ∀ m, 0 ≤ aw m) {p : Idx} (hp : ¬ Even p.2) : ¬ ((1 / dn p.1 p.2 ω + e * ((2 * (p.1 : ℝ) + 1) / dn p.1 p.2 ω)) * omegaXw ρ J M wX p ≤
      N0w ρ ω kk μ₀ p + Newe ρ ω e kk μ₀ p + Few ρ (Afc wf ef) kk μ₀ p + ∑ m ∈ modd M, Lw ρ J m (aw m) p) := by
  have hLnn : 0 ≤ ∑ m ∈ modd M, Lw ρ J m (aw m) p := Finset.sum_nonneg fun m _ => Lw_nonneg hρ.le (haw0 m) J m p
  have hdn := dn_pos p.1 p.2 ω
  have hrp : 0 < ρ ^ p.1 := pow_pos hρ _
  by_cases hn : IsNear kk μ₀ p
  · have hnB : p ∉ blockF J M := by
      intro hB
      have h1 := near_abs hμ hn
      have h2 := (mem_blockF.1 hB).2
      have h3 : (|p.2| : ℝ) ≤ M := by exact_mod_cast h2
      have h4 : |(p.2 : ℝ)| = ((|p.2| : ℤ) : ℝ) := by simp
      have h5 : ((M₂ + 2 - kk : ℕ) : ℝ) ≥ (M : ℝ) + 1 := by
        have : M + 1 ≤ M₂ + 2 - kk := by omega
        exact_mod_cast this
      rw [h4] at h1
      linarith
    have : omegaXw ρ J M wX p = ρ ^ p.1 := by simp [omegaXw, hnB]
    rw [this]
    simp only [N0w, Newe, Few, hn, ite_true]
    have h0 : 0 ≤ Few ρ (Afc wf ef) kk μ₀ p := by simp [Few, hn]
    have h1 : (1 / dn p.1 p.2 ω + e * ((2 * (p.1 : ℝ) + 1) / dn p.1 p.2 ω)) * ρ ^ p.1 =
        ρ ^ p.1 / dn p.1 p.2 ω + ρ ^ p.1 * (e * ((2 * (p.1 : ℝ) + 1) / dn p.1 p.2 ω)) := by ring
    simp only [Few, hn, ite_true] at h0 ⊢
    linarith
  · simp only [N0w, Newe, Few, hn, ite_false, add_zero, zero_add]
    by_cases hB : p ∈ blockF J M
    · have : omegaXw ρ J M wX p = wX p * ρ ^ p.1 := by simp [omegaXw, hB]
      rw [this]
      have hm : p.2.natAbs ∈ modd M := by
        unfold modd
        rw [Finset.mem_filter, Finset.mem_range]
        refine ⟨?_, Int.natAbs_odd.2 (by simpa using hp)⟩
        have h := (mem_blockF.1 hB).2
        rw [Int.abs_eq_natAbs] at h
        omega
      have h1 : Lw ρ J p.2.natAbs (aw p.2.natAbs) p ≤ ∑ m ∈ modd M, Lw ρ J m (aw m) p :=
        Finset.single_le_sum (f := fun m => Lw ρ J m (aw m) p) (fun m _ => Lw_nonneg hρ.le (haw0 m) J m p) hm
      have h2 : Lw ρ J p.2.natAbs (aw p.2.natAbs) p = aw p.2.natAbs * ρ ^ p.1 := by
        simp [Lw, (mem_blockF.1 hB).1]
      have h3 := haw p hB hp
      have h4 : (1 / dn p.1 p.2 ω + e * ((2 * (p.1 : ℝ) + 1) / dn p.1 p.2 ω)) * (wX p * ρ ^ p.1) ≤ aw p.2.natAbs * ρ ^ p.1 := by
        calc _ = (wX p * (1 / dn p.1 p.2 ω + e * ((2 * (p.1 : ℝ) + 1) / dn p.1 p.2 ω))) * ρ ^ p.1 := by ring
          _ ≤ _ := mul_le_mul_of_nonneg_right h3 hrp.le
      have hAf : 0 ≤ Afc wf ef := Afc_nonneg (he0.trans hef)
      have : 0 ≤ Afc wf ef * ρ ^ p.1 := mul_nonneg hAf hrp.le
      linarith
    · have : omegaXw ρ J M wX p = ρ ^ p.1 := by simp [omegaXw, hB]
      rw [this]
      have := norm_a_le_Af he0 hef hwf0 hwf hp
      have h4 := mul_le_mul_of_nonneg_right this hrp.le
      linarith
theorem wrong_vW_zero (r : ℝ) (m : ℤ) (p : Idx) : ¬ (vW r 0 m p = r ^ p.1) := by simp [vW]
theorem wrong_N0w_le {ρ ω xx : ℝ} (hρ : 0 ≤ ρ) (hxx : 0 < xx) {kk : ℕ} {μ₀ : ℤ} {p : Idx}
    (h : IsNear kk μ₀ p → xx ≤ dn p.1 p.2 ω) : ¬ (N0w ρ ω kk μ₀ p ≤ (1 / xx) * vW ρ 0 μ₀ p) := by
  rw [vW_zero]
  unfold N0w
  split_ifs with hn
  · rw [one_div_mul_eq_div]
    exact div_le_div_of_nonneg_left (pow_nonneg hρ _) hxx (h hn)
  · positivity
theorem wrong_Few_le {ρ Af σ : ℝ} (hρ : 0 ≤ ρ) (hA : 0 ≤ Af) (hσ : 0 ≤ σ) (kk : ℕ) (μ₀ : ℤ) (p : Idx) : ¬ (Few ρ Af kk μ₀ p ≤ (Af * Real.exp (-(σ * kk))) * vW ρ σ μ₀ p) := by
  unfold Few vW
  split_ifs with hn
  · have := Real.exp_pos (-(σ * kk))
    have := Real.exp_pos (σ * |(p.2 : ℝ) - μ₀|)
    positivity
  · have hk : (kk : ℝ) ≤ |(p.2 : ℝ) - μ₀| := not_lt.1 hn
    have h1 : 1 ≤ Real.exp (-(σ * kk)) * Real.exp (σ * |(p.2 : ℝ) - μ₀|) := by
      rw [← Real.exp_add]
      exact Real.one_le_exp (by nlinarith)
    have h2 : 0 ≤ Af * ρ ^ p.1 := mul_nonneg hA (pow_nonneg hρ _)
    calc Af * ρ ^ p.1 = Af * ρ ^ p.1 * 1 := by ring
      _ ≤ Af * ρ ^ p.1 * (Real.exp (-(σ * kk)) * Real.exp (σ * |(p.2 : ℝ) - μ₀|)) := mul_le_mul_of_nonneg_left h1 h2
      _ = _ := by ring
theorem wrong_Lw_le {ρ σ aw : ℝ} (hρ : 0 ≤ ρ) (haw : 0 ≤ aw) (hσ : 0 ≤ σ) (J m n : ℕ) {μ₀ : ℤ} (hn : n + m ≤ μ₀.natAbs) (p : Idx) : ¬ (Lw ρ J m aw p ≤ (aw * Real.exp (-(σ * n))) * vW ρ σ μ₀ p) := by
  unfold Lw vW
  split_ifs with h
  · have hk : (n : ℝ) ≤ |(p.2 : ℝ) - μ₀| := by
      have h1 : ((μ₀.natAbs : ℕ) : ℝ) = |(μ₀ : ℝ)| := by rw [Nat.cast_natAbs]; simp
      have h2 : ((p.2.natAbs : ℕ) : ℝ) = |(p.2 : ℝ)| := by rw [Nat.cast_natAbs]; simp
      have h3 : (n : ℝ) + m ≤ μ₀.natAbs := by exact_mod_cast hn
      have h4 : |(μ₀ : ℝ)| ≤ |(p.2 : ℝ)| + |(p.2 : ℝ) - μ₀| := by
        have := abs_sub_abs_le_abs_sub (μ₀ : ℝ) (p.2 : ℝ)
        have h5 : |(p.2 : ℝ) - μ₀| = |(μ₀ : ℝ) - p.2| := abs_sub_comm _ _
        linarith
      rw [h.2] at h2
      linarith
    have h1 : 1 ≤ Real.exp (-(σ * n)) * Real.exp (σ * |(p.2 : ℝ) - μ₀|) := by
      rw [← Real.exp_add]
      exact Real.one_le_exp (by nlinarith)
    have h2 : 0 ≤ aw * ρ ^ p.1 := mul_nonneg haw (pow_nonneg hρ _)
    calc aw * ρ ^ p.1 = aw * ρ ^ p.1 * 1 := by ring
      _ ≤ aw * ρ ^ p.1 * (Real.exp (-(σ * n)) * Real.exp (σ * |(p.2 : ℝ) - μ₀|)) := mul_le_mul_of_nonneg_left h1 h2
      _ = _ := by ring
  · have := Real.exp_pos (-(σ * n))
    have := Real.exp_pos (σ * |(p.2 : ℝ) - μ₀|)
    positivity
end Pointwise
section T2
omit [Fact (0 < ρ)] in
theorem wrong_uW_zero (r : ℝ) (p : Idx) : ¬ (uW r 0 p = r ^ p.1) := by simp [uW]
open scoped Classical in
omit [Fact (0 < ρ)] in
theorem wrong_mid1_nonneg {ρ : ℝ} (hρ : 0 ≤ ρ) (xx : ℝ) (kk : ℕ) (μ₀ : ℤ) (q : Idx) : ¬ (0 ≤ mid1 ρ xx kk μ₀ q) := by
  unfold mid1; split_ifs
  · positivity
  · exact le_rfl
theorem wrong_v_le_Af {ρ ω wf Af : ℝ} (hρ : 0 ≤ ρ) {kk M₂ : ℕ} (hkk : kk ≤ M₂ + 1) {μ₀ : ℤ} (hμ : M₂ + 2 ≤ μ₀.natAbs)
    (hwf0 : 0 < wf) (hwf : wf ≤ |ω|) (hAf0 : 1 / Real.sqrt (1 + wf ^ 2) ≤ Af) (o : Idx) : ¬ (N0w ρ ω kk μ₀ o + Few ρ Af kk μ₀ o ≤ Af * ρ ^ o.1) := by
  by_cases ho : IsNear kk μ₀ o
  · simp only [N0w, Few, ho, ite_true, add_zero]
    have hxx : wf ≤ ((M₂ + 2 - kk : ℕ) : ℝ) * wf := by
      have : (1 : ℝ) ≤ ((M₂ + 2 - kk : ℕ) : ℝ) := by
        have : 1 ≤ M₂ + 2 - kk := by omega
        exact_mod_cast this
      nlinarith
    have hn : ((M₂ + 2 - kk : ℕ) : ℝ) * wf ≤ |(o.2 : ℝ) * ω| := by
      have := near_abs hμ ho
      calc ((M₂ + 2 - kk : ℕ) : ℝ) * wf ≤ |(o.2 : ℝ)| * |ω| := mul_le_mul this hwf hwf0.le (abs_nonneg _)
        _ = _ := by rw [abs_mul]
    have h1 := dn_ge_a (j := o.1) (ν := o.2) (ω := ω) (a := ((M₂ + 2 - kk : ℕ) : ℝ) * wf) (by positivity) hn
    have h2 : Real.sqrt (1 + wf ^ 2) ≤ dn o.1 o.2 ω := by
      refine le_trans (Real.sqrt_le_sqrt ?_) h1
      have : (1 : ℝ) ≤ (2 * (o.1 : ℝ) + 1) ^ 2 := by nlinarith [(Nat.cast_nonneg o.1 : (0 : ℝ) ≤ o.1)]
      have : wf ^ 2 ≤ (((M₂ + 2 - kk : ℕ) : ℝ) * wf) ^ 2 := pow_le_pow_left₀ hwf0.le hxx 2
      linarith
    have hs : 0 < Real.sqrt (1 + wf ^ 2) := Real.sqrt_pos.2 (by positivity)
    have h3 : 1 / dn o.1 o.2 ω ≤ 1 / Real.sqrt (1 + wf ^ 2) := one_div_le_one_div_of_le hs h2
    have hρo : 0 ≤ ρ ^ o.1 := pow_nonneg hρ _
    calc ρ ^ o.1 / dn o.1 o.2 ω = ρ ^ o.1 * (1 / dn o.1 o.2 ω) := by ring
      _ ≤ ρ ^ o.1 * Af := mul_le_mul_of_nonneg_left (h3.trans hAf0) hρo
      _ = _ := by ring
  · simp only [N0w, Few, ho, ite_false, zero_add]; exact le_rfl
theorem wrong_second_ge {ρ σ Af : ℝ} (hρ : 0 ≤ ρ) (hσ : 0 ≤ σ) (hA : 0 ≤ Af) {kk : ℕ} {μ₀ : ℤ} (p q : Idx)
    (h : (kk : ℝ) ≤ |(p.2 : ℝ)| + |(q.2 : ℝ) - μ₀|) : ¬ (Af * ρ ^ (p + q).1 ≤ uW ρ σ p * ((Af * Real.exp (-(σ * kk))) * vW ρ σ μ₀ q)) := by
  unfold uW vW
  have h1 : 1 ≤ Real.exp (-(σ * kk)) * (Real.exp (σ * |(p.2 : ℝ)|) * Real.exp (σ * |(q.2 : ℝ) - μ₀|)) := by
    rw [← Real.exp_add, ← Real.exp_add]
    exact Real.one_le_exp (by nlinarith)
  have h2 : 0 ≤ Af * ρ ^ (p + q).1 := mul_nonneg hA (pow_nonneg hρ _)
  have e1 : ρ ^ (p + q).1 = ρ ^ p.1 * ρ ^ q.1 := by simp [pow_add]
  calc Af * ρ ^ (p + q).1 = Af * ρ ^ (p + q).1 * 1 := by ring
    _ ≤ Af * ρ ^ (p + q).1 * (Real.exp (-(σ * kk)) * (Real.exp (σ * |(p.2 : ℝ)|) * Real.exp (σ * |(q.2 : ℝ) - μ₀|))) :=
        mul_le_mul_of_nonneg_left h1 h2
    _ = _ := by rw [e1]; ring
theorem wrong_pathwise {ρ ω wf Af σ : ℝ} (hρ : 0 ≤ ρ) (hσ : 0 ≤ σ) {kk M₂ : ℕ} (hkk : kk ≤ M₂ + 1) {μ₀ : ℤ} (hμ : M₂ + 2 ≤ μ₀.natAbs)
    (hwf0 : 0 < wf) (hwf : wf ≤ |ω|) (hAf0 : 1 / Real.sqrt (1 + wf ^ 2) ≤ Af) (p q : Idx) : ¬ (N0w ρ ω kk μ₀ (p + q) + Few ρ Af kk μ₀ (p + q) ≤
      ρ ^ p.1 * mid1 ρ (((M₂ + 2 - kk : ℕ) : ℝ) * wf) kk μ₀ q +
        uW ρ σ p * ((Af * Real.exp (-(σ * kk))) * vW ρ σ μ₀ q)) := by
  have hxx : ((M₂ + 2 - kk : ℕ) : ℝ) * wf ≥ wf := by
    have : (1 : ℝ) ≤ ((M₂ + 2 - kk : ℕ) : ℝ) := by
      have : 1 ≤ M₂ + 2 - kk := by omega
      exact_mod_cast this
    nlinarith
  set xx := ((M₂ + 2 - kk : ℕ) : ℝ) * wf with hxxdef
  have hxx0 : 0 < xx := by linarith
  have hA0 : 0 ≤ Af := le_trans (by positivity) hAf0
  have h2nn : 0 ≤ uW ρ σ p * ((Af * Real.exp (-(σ * kk))) * vW ρ σ μ₀ q) := by
    have := uW_nonneg hρ σ p
    have := vW_nonneg hρ σ μ₀ q
    have := Real.exp_pos (-(σ * kk))
    positivity
  have h1nn : 0 ≤ ρ ^ p.1 * mid1 ρ xx kk μ₀ q := mul_nonneg (pow_nonneg hρ _) (mid1_nonneg hρ _ _ _ _)
  by_cases hq : IsNear kk μ₀ q
  · by_cases ho : IsNear kk μ₀ (p + q)
    · simp only [N0w, Few, ho, ite_true, add_zero]
      have hn := dn_ge_xx (kk := kk) (M₂ := M₂) hμ hwf0.le hwf ho
      have hn' : Real.sqrt ((2 * ((p + q).1 : ℝ) + 1) ^ 2 + xx ^ 2) ≤ dn (p + q).1 (p + q).2 ω := by
        refine dn_ge_a (j := (p + q).1) (ν := (p + q).2) (ω := ω) (a := xx) hxx0.le ?_
        have := near_abs hμ ho
        calc xx = ((M₂ + 2 - kk : ℕ) : ℝ) * wf := rfl
          _ ≤ |((p + q).2 : ℝ)| * |ω| := mul_le_mul this hwf hwf0.le (abs_nonneg _)
          _ = _ := by rw [abs_mul]
      have hj : (q.1 : ℝ) ≤ ((p + q).1 : ℝ) := by
        have : q.1 ≤ (p + q).1 := by simp
        exact_mod_cast this
      have hs : Real.sqrt ((2 * (q.1 : ℝ) + 1) ^ 2 + xx ^ 2) ≤ dn (p + q).1 (p + q).2 ω := by
        refine le_trans (Real.sqrt_le_sqrt ?_) hn'
        have : (0 : ℝ) ≤ 2 * (q.1 : ℝ) + 1 := by positivity
        nlinarith
      have hspos : 0 < Real.sqrt ((2 * (q.1 : ℝ) + 1) ^ 2 + xx ^ 2) := Real.sqrt_pos.2 (by positivity)
      have : ρ ^ (p + q).1 / dn (p + q).1 (p + q).2 ω ≤ ρ ^ p.1 * (ρ ^ q.1 * (1 / Real.sqrt ((2 * (q.1 : ℝ) + 1) ^ 2 + xx ^ 2))) := by
        have e1 : ρ ^ (p + q).1 = ρ ^ p.1 * ρ ^ q.1 := by simp [pow_add]
        rw [e1]
        have : 1 / dn (p + q).1 (p + q).2 ω ≤ 1 / Real.sqrt ((2 * (q.1 : ℝ) + 1) ^ 2 + xx ^ 2) :=
          one_div_le_one_div_of_le hspos hs
        calc ρ ^ p.1 * ρ ^ q.1 / dn (p + q).1 (p + q).2 ω = ρ ^ p.1 * (ρ ^ q.1 * (1 / dn (p + q).1 (p + q).2 ω)) := by ring
          _ ≤ ρ ^ p.1 * (ρ ^ q.1 * (1 / Real.sqrt ((2 * (q.1 : ℝ) + 1) ^ 2 + xx ^ 2))) :=
              mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_left this (pow_nonneg hρ _)) (pow_nonneg hρ _)
      simp only [mid1, hq, ite_true]
      linarith
    · have h1 := v_le_Af hρ hkk hμ hwf0 hwf hAf0 (p + q)
      have h2 : (kk : ℝ) ≤ |(p.2 : ℝ)| + |(q.2 : ℝ) - μ₀| := by
        have : (kk : ℝ) ≤ |((p + q).2 : ℝ) - μ₀| := not_lt.1 ho
        have h3 : (((p + q).2 : ℤ) : ℝ) - μ₀ = (p.2 : ℝ) + ((q.2 : ℝ) - μ₀) := by simp; ring
        rw [h3] at this
        exact this.trans (abs_add_le _ _)
      have h4 := second_ge (σ := σ) hρ hσ hA0 p q h2
      linarith
  · have h1 := v_le_Af hρ hkk hμ hwf0 hwf hAf0 (p + q)
    have h2 : (kk : ℝ) ≤ |(p.2 : ℝ)| + |(q.2 : ℝ) - μ₀| := by
      have : (kk : ℝ) ≤ |(q.2 : ℝ) - μ₀| := not_lt.1 hq
      linarith [abs_nonneg (p.2 : ℝ)]
    have h4 := second_ge (σ := σ) hρ hσ hA0 p q h2
    linarith
theorem wrong_mid1_B {ρ ω wf : ℝ} (hρ : 0 < ρ) {kk M₂ : ℕ} (hkk : kk ≤ M₂ + 1) {μ₀ : ℤ} (hμ : M₂ + 2 ≤ μ₀.natAbs)
    (hwf0 : 0 < wf) (hwf : wf ≤ |ω|) (j : ℕ) (μ : ℤ) : ¬ (‖(2 * (j + 1 : ℂ)) / ((2 * (j + 1) : ℂ) + Complex.I * μ * (ω : ℂ))‖ *
        mid1 ρ (((M₂ + 2 - kk : ℕ) : ℝ) * wf) kk μ₀ (j, μ) ≤
      (1 / (2 * (((M₂ + 2 - kk : ℕ) : ℝ) * wf)) + 1 / (((M₂ + 2 - kk : ℕ) : ℝ) * wf) ^ 2) / ρ * vW ρ 0 μ₀ (j + 1, μ)) := by
  have hxx : wf ≤ ((M₂ + 2 - kk : ℕ) : ℝ) * wf := by
    have : (1 : ℝ) ≤ ((M₂ + 2 - kk : ℕ) : ℝ) := by
      have : 1 ≤ M₂ + 2 - kk := by omega
      exact_mod_cast this
    nlinarith
  set xx := ((M₂ + 2 - kk : ℕ) : ℝ) * wf with hxxdef
  have hxx0 : 0 < xx := by linarith
  rw [vW_zero]
  unfold mid1
  split_ifs with hn
  · rw [norm_b]
    have hnr := near_abs (p := (j, μ)) hμ hn
    have hmw : xx ≤ |(μ : ℝ) * ω| := by
      calc xx = ((M₂ + 2 - kk : ℕ) : ℝ) * wf := rfl
        _ ≤ |((j, μ).2 : ℝ)| * |ω| := mul_le_mul hnr hwf hwf0.le (abs_nonneg _)
        _ = _ := by rw [abs_mul]
    have h1 := dnB_ge_a (j := j) (ν := μ) (ω := ω) (a := xx) hxx0.le hmw
    have hs : 0 < Real.sqrt ((2 * (j : ℝ) + 2) ^ 2 + xx ^ 2) := Real.sqrt_pos.2 (by positivity)
    have hb : (2 * (j : ℝ) + 2) / dnB j μ ω ≤ (2 * (j : ℝ) + 2) / Real.sqrt ((2 * (j : ℝ) + 2) ^ 2 + xx ^ 2) :=
      div_le_div_of_nonneg_left (by positivity) hs h1
    have hab := ab_le (t := 2 * (j : ℝ) + 1) (a := xx) (by positivity) hxx0
    have e1 : (2 * (j : ℝ) + 1 + 1) = 2 * (j : ℝ) + 2 := by ring
    rw [e1] at hab
    have hρj : 0 < ρ ^ j := pow_pos hρ _
    calc (2 * (j : ℝ) + 2) / dnB j μ ω * (ρ ^ j * (1 / Real.sqrt ((2 * (j : ℝ) + 1) ^ 2 + xx ^ 2)))
        = ρ ^ j * ((2 * (j : ℝ) + 2) / dnB j μ ω * (1 / Real.sqrt ((2 * (j : ℝ) + 1) ^ 2 + xx ^ 2))) := by ring
      _ ≤ ρ ^ j * ((2 * (j : ℝ) + 2) / Real.sqrt ((2 * (j : ℝ) + 2) ^ 2 + xx ^ 2) *
            (1 / Real.sqrt ((2 * (j : ℝ) + 1) ^ 2 + xx ^ 2))) := by
          refine mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_right hb (by positivity)) hρj.le
      _ ≤ ρ ^ j * (1 / (2 * xx) + 1 / xx ^ 2) := by
          refine mul_le_mul_of_nonneg_left ?_ hρj.le
          calc _ = 1 / Real.sqrt ((2 * (j : ℝ) + 1) ^ 2 + xx ^ 2) * ((2 * (j : ℝ) + 2) / Real.sqrt ((2 * (j : ℝ) + 2) ^ 2 + xx ^ 2)) := by ring
            _ ≤ _ := hab
      _ = _ := by rw [pow_succ]; field_simp; ring
  · simp only [mul_zero]
    have : 0 ≤ (1 / (2 * xx) + 1 / xx ^ 2) / ρ * ρ ^ (j + 1) := by positivity
    exact this
theorem wrong_bd_T2_near {ρ : ℝ} [Fact (0 < ρ)] {σ : ℝ} (hσ : 0 ≤ σ) {e ω wf Af : ℝ} (hω : ω ≠ 0) {kk M₂ : ℕ} (hkk : kk ≤ M₂ + 1) {μ₀ : ℤ}
    (hμ : M₂ + 2 ≤ μ₀.natAbs) (hwf0 : 0 < wf) (hwf : wf ≤ |ω|) (hAf0 : 1 / Real.sqrt (1 + wf ^ 2) ≤ Af) {Y E : S ρ}
    {cn Wn Gn y1 z1 r1 cσ Wσ Gσ y1σ z1σ r1σ : ℝ} (hF0 : FieldBd ρ 0 e (ω : ℂ) Y E cn Wn Gn y1 z1 r1)
    (hFσ : FieldBd ρ σ e (ω : ℂ) Y E cσ Wσ Gσ y1σ z1σ r1σ) {K0 Kσ D0 Dσ : ℝ} {k₁ d' : S ρ}
    (hk0 : Bd (vW ρ 0 μ₀) K0 k₁) (hkσ : Bd (vW ρ σ μ₀) Kσ k₁) (hd0 : Bd (vW ρ 0 μ₀) D0 d') (hdσ : Bd (vW ρ σ μ₀) Dσ d') : ¬ (Bd (fun p => N0w ρ ω kk μ₀ p + Few ρ Af kk μ₀ p)
      (cn * (ggc (((M₂ + 2 - kk : ℕ) : ℝ) * wf) / ρ * (Wn * (ρ * D0 / 2) + cn * K0)) +
        cσ * (ρ⁻¹ * (Wσ * (ρ * Dσ / 2) + cσ * Kσ)) * (Af * Real.exp (-(σ * kk)))) (T2of (ω : ℂ) Y E k₁ d')) := by
  have hρ : 0 < ρ := Fact.out
  have hA0 : 0 ≤ Af := le_trans (by positivity) hAf0
  set xx := ((M₂ + 2 - kk : ℕ) : ℝ) * wf with hxxdef
  have hM0 := bd_M hρ le_rfl hF0 hk0 hd0
  have hMσ := bd_M hρ hσ hFσ hkσ hdσ
  have hC0 : Bd (fun p : Idx => ρ ^ p.1) cn (cOf ρ E) := by
    refine hF0.c.mono_v fun p => ?_
    rw [uW_zero]
  have hv1 : Bd (mid1 ρ xx kk μ₀) (ggc xx / ρ * (Wn * (ρ * D0 / 2) + cn * K0)) (Bop ρ 0 (ω : ℂ) (Mof Y E k₁ d')) := by
    refine Bd.Bop_gen hω (v' := fun p => (ggc xx / ρ) * vW ρ 0 μ₀ p) ?_ (hM0.scale (by unfold ggc; positivity))
    intro j μ
    exact mid1_B hρ hkk hμ hwf0 hwf j μ
  have hv2 := (Bd.Bop_vW hρ hω hMσ).scale (c := Af * Real.exp (-(σ * kk))) (by positivity)
  have := Bd.mul (v := fun p => N0w ρ ω kk μ₀ p + Few ρ Af kk μ₀ p) (u1 := fun p : Idx => ρ ^ p.1) (u2 := uW ρ σ)
    (v1 := mid1 ρ xx kk μ₀) (v2 := fun p => (Af * Real.exp (-(σ * kk))) * vW ρ σ μ₀ p)
    (fun p => add_nonneg (N0w_nonneg hρ.le _ _ _ _) (Few_nonneg hρ.le hA0 _ _ _))
    (mid1_nonneg hρ.le _ _ _) (fun p => mul_nonneg (by positivity) (vW_nonneg hρ.le σ μ₀ p))
    (fun p q => pathwise hρ.le hσ hkk hμ hwf0 hwf hAf0 p q) hC0 hv1 hFσ.c hv2
  unfold T2of
  refine this.mono_C (le_of_eq ?_)
  ring
theorem wrong_bd_T1_near {ρ : ℝ} [Fact (0 < ρ)] {σ : ℝ} (hσ : 0 ≤ σ) {e ω wf Af : ℝ} {kk M₂ : ℕ} (hkk : kk ≤ M₂ + 1) {μ₀ : ℤ}
    (hμ : M₂ + 2 ≤ μ₀.natAbs) (hwf0 : 0 < wf) (hwf : wf ≤ |ω|) (hAf0 : 1 / Real.sqrt (1 + wf ^ 2) ≤ Af) {Y E : S ρ}
    {cn Wn Gn y1 z1 r1 cσ Wσ Gσ y1σ z1σ r1σ : ℝ} (hF0 : FieldBd ρ 0 e (ω : ℂ) Y E cn Wn Gn y1 z1 r1)
    (hFσ : FieldBd ρ σ e (ω : ℂ) Y E cσ Wσ Gσ y1σ z1σ r1σ) {D0 Dσ : ℝ} {d' : S ρ}
    (hd0 : Bd (vW ρ 0 μ₀) D0 d') (hdσ : Bd (vW ρ σ μ₀) Dσ d') : ¬ (Bd (fun p => N0w ρ ω kk μ₀ p + Few ρ Af kk μ₀ p)
      ((1 / (((M₂ + 2 - kk : ℕ) : ℝ) * wf)) * (Gn * (ρ * D0 / 2)) + (Af * Real.exp (-(σ * kk))) * (Gσ * (ρ * Dσ / 2)))
      (T1of (ω : ℂ) Y E d')) := by
  have hρ : 0 < ρ := Fact.out
  have hA0 : 0 ≤ Af := le_trans (by positivity) hAf0
  have hxx : wf ≤ ((M₂ + 2 - kk : ℕ) : ℝ) * wf := by
    have : (1 : ℝ) ≤ ((M₂ + 2 - kk : ℕ) : ℝ) := by
      have : 1 ≤ M₂ + 2 - kk := by omega
      exact_mod_cast this
    nlinarith
  have hxx0 : 0 < ((M₂ + 2 - kk : ℕ) : ℝ) * wf := by linarith
  have h0 := (bd_T1 hρ le_rfl hF0 hd0).scale (c := 1 / (((M₂ + 2 - kk : ℕ) : ℝ) * wf)) (by positivity)
  have hσ' := (bd_T1 hρ hσ hFσ hdσ).scale (c := Af * Real.exp (-(σ * kk))) (by positivity)
  refine (h0.add_w hσ').mono_v fun p => ?_
  have h1 := N0w_le (ω := ω) (kk := kk) (μ₀ := μ₀) (p := p) hρ.le hxx0 (fun hn => dn_ge_xx hμ hwf0.le hwf hn)
  have h2 := Few_le (σ := σ) hρ.le hA0 hσ kk μ₀ p
  linarith
theorem wrong_bd_L {ρ : ℝ} [Fact (0 < ρ)] {σ : ℝ} (hσ : 0 ≤ σ) {e ω : ℝ} (hω : ω ≠ 0) {μ₀ : ℤ} (J m n : ℕ) (hn : n + m ≤ μ₀.natAbs)
    {aw : ℝ} (haw : 0 ≤ aw) {Y E : S ρ} {cσ Wσ Gσ y1σ z1σ r1σ : ℝ} (hFσ : FieldBd ρ σ e (ω : ℂ) Y E cσ Wσ Gσ y1σ z1σ r1σ)
    {Kσ : ℝ} {k₁ d' : S ρ} (hkσ : Bd (vW ρ σ μ₀) Kσ k₁) (hdσ : Bd (vW ρ σ μ₀) (d0B ρ cσ Wσ y1σ z1σ r1σ * Kσ) d') : ¬ (Bd (Lw ρ J m aw) ((aw * Real.exp (-(σ * n))) * (opB ρ cσ Wσ Gσ y1σ z1σ r1σ * Kσ)) (deltaG (ω : ℂ) Y E k₁ d')) := by
  have hρ : 0 < ρ := Fact.out
  have h := (delta_bd hρ hσ hω hFσ hkσ hdσ).scale (c := aw * Real.exp (-(σ * n))) (by positivity)
  exact h.mono_v fun p => Lw_le hρ.le haw hσ J m n hn p
section Eterm
omit [Fact (0 < ρ)] in
theorem wrong_two_j_le_dn (j : ℕ) (ν : ℤ) (ω : ℝ) : ¬ (2 * (j : ℝ) + 1 ≤ dn j ν ω) := by
  unfold dn
  refine Real.le_sqrt_of_sq_le ?_
  nlinarith [sq_nonneg ((ν : ℝ) * ω)]
theorem wrong_le_rpow_div {x t : ℝ} (hx : 1 < x) : ¬ (t ≤ Real.exp (t * Real.log x) / (Real.exp 1 * Real.log x)) := by
  have hL : 0 < Real.log x := Real.log_pos hx
  rw [le_div_iff₀ (by positivity)]
  have := Real.add_one_le_exp (t * Real.log x - 1)
  have h2 : Real.exp (t * Real.log x - 1) = Real.exp (t * Real.log x) / Real.exp 1 := by
    rw [Real.exp_sub]
  rw [h2] at this
  have h3 : t * Real.log x ≤ Real.exp (t * Real.log x) / Real.exp 1 := by linarith
  rw [le_div_iff₀ (Real.exp_pos 1)] at h3
  nlinarith
theorem wrong_Newe_le_1 {ρ ω e : ℝ} (hρ : 0 ≤ ρ) (he : 0 ≤ e) (kk : ℕ) (μ₀ : ℤ) (p : Idx) : ¬ (Newe ρ ω e kk μ₀ p ≤ e * vW ρ 0 μ₀ p) := by
  rw [vW_zero]
  unfold Newe
  split_ifs
  · have h1 : (2 * (p.1 : ℝ) + 1) / dn p.1 p.2 ω ≤ 1 := by
      rw [div_le_one (dn_pos _ _ _)]; exact two_j_le_dn _ _ _
    have h2 : 0 ≤ ρ ^ p.1 := pow_nonneg hρ _
    calc ρ ^ p.1 * (e * ((2 * (p.1 : ℝ) + 1) / dn p.1 p.2 ω)) ≤ ρ ^ p.1 * (e * 1) :=
          mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_left h1 he) h2
      _ = _ := by ring
  · exact mul_nonneg he (pow_nonneg hρ _)
theorem wrong_Newe_le_2 {ρ ω e xx x' : ℝ} (hρ : 0 < ρ) (he : 0 ≤ e) (hxx : 0 < xx) (hx' : 1 < x') (j₀ : ℕ) (kk : ℕ) (μ₀ : ℤ) (p : Idx)
    (hn : IsNear kk μ₀ p → xx ≤ dn p.1 p.2 ω) : ¬ (Newe ρ ω e kk μ₀ p ≤ (e / xx) * ((2 * (j₀ : ℝ) + 1) * vW ρ 0 μ₀ p + lamc x' * (x' ^ j₀)⁻¹ * vW (ρ * x') 0 μ₀ p)) := by
  rw [vW_zero, vW_zero]
  unfold Newe
  split_ifs with hnear
  · have hxd := hn hnear
    have hd := dn_pos p.1 p.2 ω
    have hL : 0 < Real.log x' := Real.log_pos hx'
    have hx0 : 0 < x' := by linarith
    have h1 : (2 * (p.1 : ℝ) + 1) / dn p.1 p.2 ω ≤ (2 * (p.1 : ℝ) + 1) / xx :=
      div_le_div_of_nonneg_left (by positivity) hxx hxd
    have h2 : (2 * (p.1 : ℝ) + 1) ≤ (2 * (j₀ : ℝ) + 1) + 2 * (Real.exp (((p.1 : ℝ) - j₀) * Real.log x') / (Real.exp 1 * Real.log x')) := by
      by_cases hj : (j₀ : ℝ) ≤ p.1
      · have := le_rpow_div (t := (p.1 : ℝ) - j₀) hx'
        linarith
      · have hj := not_le.1 hj
        have : 0 ≤ Real.exp (((p.1 : ℝ) - j₀) * Real.log x') / (Real.exp 1 * Real.log x') := by positivity
        linarith
    have h3 : ρ ^ p.1 * Real.exp (((p.1 : ℝ) - j₀) * Real.log x') = (ρ * x') ^ p.1 * (x' ^ j₀)⁻¹ := by
      have e1 : Real.exp (((p.1 : ℝ) - j₀) * Real.log x') = x' ^ p.1 / x' ^ j₀ := by
        rw [sub_mul, Real.exp_sub, Real.exp_nat_mul, Real.exp_nat_mul, Real.exp_log hx0]
      rw [e1, mul_pow]; ring
    have hρp : 0 ≤ ρ ^ p.1 := pow_nonneg hρ.le _
    calc ρ ^ p.1 * (e * ((2 * (p.1 : ℝ) + 1) / dn p.1 p.2 ω)) ≤ ρ ^ p.1 * (e * ((2 * (p.1 : ℝ) + 1) / xx)) :=
          mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_left h1 he) hρp
      _ = (e / xx) * (ρ ^ p.1 * (2 * (p.1 : ℝ) + 1)) := by ring
      _ ≤ (e / xx) * (ρ ^ p.1 * ((2 * (j₀ : ℝ) + 1) + 2 * (Real.exp (((p.1 : ℝ) - j₀) * Real.log x') / (Real.exp 1 * Real.log x')))) :=
          mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_left h2 hρp) (by positivity)
      _ = (e / xx) * ((2 * (j₀ : ℝ) + 1) * ρ ^ p.1 + lamc x' * (x' ^ j₀)⁻¹ * (ρ * x') ^ p.1) := by
          unfold lamc
          have : ρ ^ p.1 * (2 * (Real.exp (((p.1 : ℝ) - j₀) * Real.log x') / (Real.exp 1 * Real.log x'))) =
              2 / (Real.exp 1 * Real.log x') * ((ρ ^ p.1 * Real.exp (((p.1 : ℝ) - j₀) * Real.log x'))) := by ring
          rw [mul_add, this, h3]; ring
  · have : 0 ≤ (e / xx) * ((2 * (j₀ : ℝ) + 1) * ρ ^ p.1 + lamc x' * (x' ^ j₀)⁻¹ * (ρ * x') ^ p.1) := by
      have hL : 0 < Real.log x' := Real.log_pos hx'
      have hx0 : 0 < x' := by linarith
      unfold lamc
      positivity
    exact this
theorem wrong_bd_Newe {ω e xx x' : ℝ} (hρ : 0 < ρ) (he : 0 ≤ e) (hxx : 0 < xx) (hx' : 1 < x') (j₀ kk : ℕ) (μ₀ : ℤ)
    (hn : ∀ p, IsNear kk μ₀ p → xx ≤ dn p.1 p.2 ω) {B0 Bx : ℝ} {g : S ρ} (h0 : Bd (vW ρ 0 μ₀) B0 g)
    (hx : Bd (vW (ρ * x') 0 μ₀) Bx g) : ¬ (Bd (Newe ρ ω e kk μ₀) (min (e * B0) ((e / xx) * ((2 * (j₀ : ℝ) + 1) * B0 + lamc x' * (x' ^ j₀)⁻¹ * Bx))) g) := by
  have hL : 0 < Real.log x' := Real.log_pos hx'
  have hx0 : 0 < x' := by linarith
  by_cases hle : e * B0 ≤ (e / xx) * ((2 * (j₀ : ℝ) + 1) * B0 + lamc x' * (x' ^ j₀)⁻¹ * Bx)
  · rw [min_eq_left hle]
    exact (h0.scale he).mono_v fun p => Newe_le_1 hρ.le he kk μ₀ p
  · rw [min_eq_right (not_le.1 hle).le]
    have hc1 : 0 ≤ (e / xx) * (2 * (j₀ : ℝ) + 1) := by positivity
    have hc2 : 0 ≤ (e / xx) * (lamc x' * (x' ^ j₀)⁻¹) := by unfold lamc; positivity
    have := (h0.scale hc1).add_w (hx.scale hc2)
    refine (this.mono_C (le_of_eq ?_)).mono_v fun p => ?_
    · ring
    · have := Newe_le_2 (ω := ω) hρ he hxx hx' j₀ kk μ₀ p (hn p)
      calc Newe ρ ω e kk μ₀ p ≤ _ := this
        _ = _ := by ring
end Eterm
end T2
section ColY
theorem wrong_bd_colY {r : ℝ} (hr : 0 ≤ r) (σ : ℝ) (p : Idx) (hp : ¬ Even p.2) : ¬ (Bd (vW r σ p.2) (r ^ p.1) (thetaX ρ ((colY p hp : EOdd ρ) : XP ρ)).1) := by
  classical
  intro F
  have hk : ∀ q : Idx, Alg.coef q (thetaX ρ ((colY p hp : EOdd ρ) : XP ρ)).1 = if p = q then 1 else 0 := by
    intro q
    simp [colY, Alg.coef_coe, Fin1.cf_single, Finsupp.single_apply]
  simp only [hk]
  have hv : vW r σ p.2 p = r ^ p.1 := by simp [vW]
  calc ∑ q ∈ F, ‖(if p = q then (1 : ℂ) else 0)‖ * vW r σ p.2 q ≤ ∑ q ∈ F, (if p = q then vW r σ p.2 q else 0) := by
        refine Finset.sum_le_sum fun q _ => ?_
        split_ifs <;> simp
    _ ≤ r ^ p.1 := by
        rw [Finset.sum_ite_eq]
        split_ifs
        · rw [hv]
        · positivity
end ColY
section Consts
theorem wrong_const_near (K ρ xx gg Af E d0 d0s cn Wn Gn cs Ws Gs ops mvk : ℝ) (hρ : 0 < ρ) (hxx : 0 < xx) (hK : 0 ≤ K)
    (hAf : 0 ≤ Af) (hops : ops = cs ^ 2 / ρ + d0s * ((cs * Ws + ρ * Gs) / 2)) (hmv : ops * E ≤ mvk) : ¬ (((1 / xx) * (Gn * (ρ * (d0 * K) / 2)) + (Af * E) * (Gs * (ρ * (d0s * K) / 2))) +
      (cn * (gg / ρ * (Wn * (ρ * (d0 * K) / 2) + cn * K)) +
        cs * (ρ⁻¹ * (Ws * (ρ * (d0s * K) / 2) + cs * K)) * (Af * E)) ≤
    K * (gg * (cn ^ 2 / ρ + d0 * cn * Wn / 2) + d0 * ρ * Gn / (2 * xx) + Af * mvk)) := by
  have h1 : ((1 / xx) * (Gn * (ρ * (d0 * K) / 2)) + (Af * E) * (Gs * (ρ * (d0s * K) / 2))) +
      (cn * (gg / ρ * (Wn * (ρ * (d0 * K) / 2) + cn * K)) +
        cs * (ρ⁻¹ * (Ws * (ρ * (d0s * K) / 2) + cs * K)) * (Af * E)) =
      K * (gg * (cn ^ 2 / ρ + d0 * cn * Wn / 2) + d0 * ρ * Gn / (2 * xx)) + Af * K * (ops * E) := by
    rw [hops]; field_simp; ring
  rw [h1]
  have : Af * K * (ops * E) ≤ Af * K * mvk := mul_le_mul_of_nonneg_left hmv (mul_nonneg hAf hK)
  nlinarith
theorem wrong_const_sum {ι : Type*} (s : Finset ι) (K : ℝ) (hK : 0 ≤ K) (aw E ops mvv : ι → ℝ) (haw : ∀ i, 0 ≤ aw i)
    (h : ∀ i ∈ s, ops i * E i ≤ mvv i) : ¬ (∑ i ∈ s, (aw i * E i) * (ops i * K) ≤ K * ∑ i ∈ s, aw i * mvv i) := by
  rw [Finset.mul_sum]
  refine Finset.sum_le_sum fun i hi => ?_
  have := mul_le_mul_of_nonneg_left (h i hi) (mul_nonneg (haw i) hK)
  nlinarith
theorem wrong_const_e (K e ef xx opx0 opx J2 j0 lam : ℝ) (he : 0 ≤ e) (hef : e ≤ ef) (hK : 0 ≤ K) (hxx : 0 < xx) (hop0 : 0 ≤ opx0)
    (hopx : 0 ≤ opx) (hlam : 0 ≤ lam) (hj : 2 * j0 + 1 ≤ J2) (hj0 : 0 ≤ j0) : ¬ (min (e * (opx0 * K)) ((e / xx) * ((2 * j0 + 1) * (opx0 * K) + lam * opx * K)) ≤
      K * (ef * min opx0 ((J2 * opx0 + lam * opx) / xx))) := by
  have hJ : 0 ≤ J2 := by linarith
  have hm0 : 0 ≤ min opx0 ((J2 * opx0 + lam * opx) / xx) := by
    refine le_min hop0 ?_
    positivity
  have h1 : min (e * (opx0 * K)) ((e / xx) * ((2 * j0 + 1) * (opx0 * K) + lam * opx * K)) ≤
      min (K * e * opx0) (K * e * ((J2 * opx0 + lam * opx) / xx)) := by
    refine min_le_min (le_of_eq (by ring)) ?_
    have : (2 * j0 + 1) * opx0 ≤ J2 * opx0 := mul_le_mul_of_nonneg_right hj hop0
    calc (e / xx) * ((2 * j0 + 1) * (opx0 * K) + lam * opx * K) = K * e * (((2 * j0 + 1) * opx0 + lam * opx) / xx) := by
          field_simp
      _ ≤ K * e * ((J2 * opx0 + lam * opx) / xx) := by
          refine mul_le_mul_of_nonneg_left ?_ (mul_nonneg hK he)
          exact div_le_div_of_nonneg_right (by linarith) hxx.le
  refine h1.trans ?_
  have h2 : min (K * e * opx0) (K * e * ((J2 * opx0 + lam * opx) / xx)) = K * e * min opx0 ((J2 * opx0 + lam * opx) / xx) := by
    rw [← mul_min_of_nonneg _ _ (mul_nonneg hK he)]
  rw [h2]
  calc K * e * min opx0 ((J2 * opx0 + lam * opx) / xx) ≤ K * ef * min opx0 ((J2 * opx0 + lam * opx) / xx) :=
        mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_left hef hK) hm0
    _ = _ := by ring
omit [Fact (0 < ρ)] in
theorem wrong_opB_nonneg {r cn Wn Gn y1 z1 r1 : ℝ} (hr : 0 < r) (hcn : 0 ≤ cn) (hWn : 0 ≤ Wn) (hGn : 0 ≤ Gn) (hy : 0 ≤ y1) (hz : 0 ≤ z1)
    (hq : qB Wn z1 r1 < 1) : ¬ (0 ≤ opB r cn Wn Gn y1 z1 r1) := by
  unfold opB d0B
  have h1 : 0 < 1 - qB Wn z1 r1 := by linarith
  positivity
end Consts
section Main
open DSS.NKConcrete in
theorem wrong_wide_column (hp : ∀ e, ParityPres ρ e) {P : Set ℝ} {e ef : ℝ} (he0 : 0 ≤ e) (hef : e ≤ ef) {x : EOdd ρ} {E₀ : S ρ}
    {ε : ℝ} {q : NNReal} (hF : FieldContrE P e (thetaX ρ (x : XP ρ)) E₀ ε q) {ω : ℝ} (hω : ω ≠ 0)
    (hxω : (thetaX ρ (x : XP ρ)).2 = (ω : ℂ)) {wf : ℝ} (hwf0 : 0 < wf) (hwf : wf ≤ |ω|)
    (X : EOdd ρ →L[ℂ] EOdd ρ) {wX : Idx → ℝ} (hw : ∀ p, 0 ≤ wX p) (J M M₂ kk : ℕ) (hkM : kk + M ≤ M₂ + 1)
    (hXout : ∀ v : EOdd ρ, (∀ p ∈ blockF J M, Alg.coef p (thetaX ρ (v : XP ρ)).1 = 0) → (thetaX ρ (v : XP ρ)).2 = 0 → X v = v)
    (hXin : ∀ (p : Idx) (hp : ¬ Even p.2), p ∈ blockF J M → ‖X (colY p hp)‖ ≤ wX p * ρ ^ p.1)
    (p₀ : Idx) (hp₀ : ¬ Even p₀.2) (hj₀ : p₀.1 ≤ J + 1) (hμ : M₂ + 2 ≤ p₀.2.natAbs)
    {aw : ℕ → ℝ} (haw0 : ∀ m, 0 ≤ aw m)
    (haw : ∀ p ∈ blockF J M, ¬ Even p.2 →
      wX p * (1 / dn p.1 p.2 ω + e * ((2 * (p.1 : ℝ) + 1) / dn p.1 p.2 ω)) ≤ aw p.2.natAbs)
    {cn Wn Gn y1 z1 r1 : ℝ} (hF0 : FieldBd ρ 0 e (ω : ℂ) (thetaX ρ (x : XP ρ)).1 E₀ cn Wn Gn y1 z1 r1)
    (hq0 : qB Wn z1 r1 < 1) {x' : ℝ} (hx' : 1 < x') {cx Wx Gx y1x z1x r1x : ℝ}
    (hFx : FieldBd (ρ * x') 0 e (ω : ℂ) (thetaX ρ (x : XP ρ)).1 E₀ cx Wx Gx y1x z1x r1x) (hqx : qB Wx z1x r1x < 1)
    {mv : ℕ → ℝ}
    (hmv : ∀ n : ℕ, ∃ (σ cσ Wσ Gσ y1σ z1σ r1σ : ℝ), 0 ≤ σ ∧
      FieldBd ρ σ e (ω : ℂ) (thetaX ρ (x : XP ρ)).1 E₀ cσ Wσ Gσ y1σ z1σ r1σ ∧ qB Wσ z1σ r1σ < 1 ∧
      opB ρ cσ Wσ Gσ y1σ z1σ r1σ * Real.exp (-(σ * n)) ≤ mv n) : ¬ (‖(ContinuousLinearMap.id ℂ (EOdd ρ) - X ∘L dFodd hp e x) (colY p₀ hp₀)‖ ≤
      ρ ^ p₀.1 * wideNum ρ J M M₂ kk wf ef x' cn Wn Gn y1 z1 r1 cx Wx Gx y1x z1x r1x mv aw) := by
  classical
  have hρ : 0 < ρ := Fact.out
  have hkk : kk ≤ M₂ + 1 := by omega
  have hxx1 : (1 : ℝ) ≤ ((M₂ + 2 - kk : ℕ) : ℝ) := by
    have : 1 ≤ M₂ + 2 - kk := by omega
    exact_mod_cast this
  have hxx0 : 0 < ((M₂ + 2 - kk : ℕ) : ℝ) * wf := by nlinarith
  set θx := thetaX ρ (x : XP ρ) with hθx
  set k : EOdd ρ := colY p₀ hp₀ with hk
  have hk1 : ∀ q : Idx, Alg.coef q (thetaX ρ (k : XP ρ)).1 = if p₀ = q then 1 else 0 := by
    intro q
    simp [hk, colY, Alg.coef_coe, Fin1.cf_single, Finsupp.single_apply]
  have hk2 : (thetaX ρ (k : XP ρ)).2 = 0 := by simp [hk, colY]
  have hp0B : p₀ ∉ blockF J M := by
    intro hB
    have h := (mem_blockF.1 hB).2
    rw [Int.abs_eq_natAbs] at h
    omega
  have hXk : X k = k := by
    refine hXout k (fun q hq => ?_) hk2
    rw [hk1 q]
    have : p₀ ≠ q := fun h => hp0B (h ▸ hq)
    simp [this]
  have hc0 : Alg.coef ((0 : ℕ), (1 : ℤ)) (thetaX ρ (k : XP ρ)).1 + Alg.coef ((0 : ℕ), (-1 : ℤ)) (thetaX ρ (k : XP ρ)).1 = 0 := by
    rw [hk1, hk1]
    have h1 : p₀ ≠ ((0 : ℕ), (1 : ℤ)) := fun h => by rw [h] at hμ; simp at hμ
    have h2 : p₀ ≠ ((0 : ℕ), (-1 : ℤ)) := fun h => by rw [h] at hμ; simp at hμ
    simp [h1, h2]
  obtain ⟨dE, t, hdE, hLeq, hcol, hθt⟩ := column_eq hp hF X k hk2 hXk hc0
  rw [hcol]
  set kθ := thetaX ρ (k : XP ρ) with hkθ
  have hFc := hF.toFieldContr
  set d' := dE kθ with hd'
  set δG := deltaG θx.2 θx.1 E₀ kθ.1 d' with hδG
  have hxωC : θx.2 = (ω : ℂ) := hxω
  have hdelta : ∀ {r σ : ℝ} (hr : 0 < r) (hσ : 0 ≤ σ) {cn Wn Gn y1 z1 r1 : ℝ}
      (hFb : FieldBd r σ e (ω : ℂ) θx.1 E₀ cn Wn Gn y1 z1 r1) (hq1 : qB Wn z1 r1 < 1),
      Bd (vW r σ p₀.2) (d0B r cn Wn y1 z1 r1 * r ^ p₀.1) d' ∧
        Bd (vW r σ p₀.2) (opB r cn Wn Gn y1 z1 r1 * r ^ p₀.1) δG := by
    intro r σ hr hσ cn Wn Gn y1 z1 r1 hFb hq1
    have hkb := bd_colY (ρ := ρ) hr.le σ p₀ hp₀
    have hd := dE_bd hr hσ hFc hω hxω hFb hq1 hLeq hk2 hkb
    refine ⟨hd, ?_⟩
    have := delta_bd hr hσ hω hFb hkb hd
    rw [hδG, hxωC]
    exact this
  choose σ cσ Wσ Gσ y1σ z1σ r1σ hσ0 hFσ hqσ hopσ using hmv
  have hρx : 0 < ρ * x' := by nlinarith
  obtain ⟨hd0, hδ0⟩ := hdelta hρ le_rfl hF0 hq0
  obtain ⟨hdx, hδx⟩ := hdelta hρx le_rfl hFx hqx
  have hAf0 : 0 ≤ Afc wf ef := Afc_nonneg (he0.trans hef)
  have hAf1 : 1 / Real.sqrt (1 + wf ^ 2) ≤ Afc wf ef := by unfold Afc; linarith
  have hnear : Bd (fun p => N0w ρ ω kk p₀.2 p + Few ρ (Afc wf ef) kk p₀.2 p)
      (((1 / (((M₂ + 2 - kk : ℕ) : ℝ) * wf)) * (Gn * (ρ * (d0B ρ cn Wn y1 z1 r1 * ρ ^ p₀.1) / 2)) +
          (Afc wf ef * Real.exp (-(σ kk * kk))) * (Gσ kk * (ρ * (d0B ρ (cσ kk) (Wσ kk) (y1σ kk) (z1σ kk) (r1σ kk) * ρ ^ p₀.1) / 2))) +
        (cn * (ggc (((M₂ + 2 - kk : ℕ) : ℝ) * wf) / ρ * (Wn * (ρ * (d0B ρ cn Wn y1 z1 r1 * ρ ^ p₀.1) / 2) + cn * ρ ^ p₀.1)) +
          cσ kk * (ρ⁻¹ * (Wσ kk * (ρ * (d0B ρ (cσ kk) (Wσ kk) (y1σ kk) (z1σ kk) (r1σ kk) * ρ ^ p₀.1) / 2) + cσ kk * ρ ^ p₀.1)) *
            (Afc wf ef * Real.exp (-(σ kk * kk))))) δG := by
    obtain ⟨hdk, -⟩ := hdelta hρ (hσ0 kk) (hFσ kk) (hqσ kk)
    have h1 := bd_T1_near (hσ0 kk) hkk hμ hwf0 hwf hAf1 hF0 (hFσ kk) hd0 hdk
    have h2 := bd_T2_near (hσ0 kk) hω hkk hμ hwf0 hwf hAf1 hF0 (hFσ kk) (bd_colY (ρ := ρ) hρ.le 0 p₀ hp₀)
      (bd_colY (ρ := ρ) hρ.le (σ kk) p₀ hp₀) hd0 hdk
    rw [hδG, deltaG_eq, hxωC]
    exact h1.add (fun p => add_nonneg (N0w_nonneg hρ.le _ _ _ _) (Few_nonneg hρ.le hAf0 _ _ _)) h2
  have hL : Bd (fun p => ∑ m ∈ modd M, Lw ρ J m (aw m) p)
      (∑ m ∈ modd M, (aw m * Real.exp (-(σ (M₂ + 2 - m) * ((M₂ + 2 - m : ℕ) : ℝ)))) *
        (opB ρ (cσ (M₂ + 2 - m)) (Wσ (M₂ + 2 - m)) (Gσ (M₂ + 2 - m)) (y1σ (M₂ + 2 - m)) (z1σ (M₂ + 2 - m))
          (r1σ (M₂ + 2 - m)) * ρ ^ p₀.1)) δG := by
    refine Bd.sum_w (modd M) (fun m hm => ?_)
    have hmM : m ≤ M := by
      have := (Finset.mem_filter.1 hm).1
      rw [Finset.mem_range] at this; omega
    obtain ⟨hdk, -⟩ := hdelta hρ (hσ0 (M₂ + 2 - m)) (hFσ (M₂ + 2 - m)) (hqσ (M₂ + 2 - m))
    have := bd_L (hσ0 (M₂ + 2 - m)) hω J m (M₂ + 2 - m) (by omega) (haw0 m) (hFσ (M₂ + 2 - m))
      (bd_colY (ρ := ρ) hρ.le (σ (M₂ + 2 - m)) p₀ hp₀) hdk
    rw [hδG, hxωC]
    exact this
  have hE : Bd (Newe ρ ω e kk p₀.2)
      (min (e * (opB ρ cn Wn Gn y1 z1 r1 * ρ ^ p₀.1))
        ((e / (((M₂ + 2 - kk : ℕ) : ℝ) * wf)) * ((2 * (p₀.1 : ℝ) + 1) * (opB ρ cn Wn Gn y1 z1 r1 * ρ ^ p₀.1) +
          lamc x' * (x' ^ p₀.1)⁻¹ * (opB (ρ * x') cx Wx Gx y1x z1x r1x * (ρ * x') ^ p₀.1)))) δG :=
    bd_Newe hρ he0 hxx0 hx' p₀.1 kk p₀.2 (fun p hn => dn_ge_xx hμ hwf0.le hwf hn) hδ0 hδx
  have hall := (hnear.add_w hL).add_w hE
  have hWnn : ∀ p, 0 ≤ (N0w ρ ω kk p₀.2 p + Few ρ (Afc wf ef) kk p₀.2 p) + ∑ m ∈ modd M, Lw ρ J m (aw m) p +
      Newe ρ ω e kk p₀.2 p := fun p =>
    add_nonneg (add_nonneg (add_nonneg (N0w_nonneg hρ.le _ _ _ _) (Few_nonneg hρ.le hAf0 _ _ _))
      (Finset.sum_nonneg fun m _ => Lw_nonneg hρ.le (haw0 m) J m p)) (Newe_nonneg hρ.le he0 _ _ _ _)
  apply normX_le J M X hw hXout hXin t (by rw [hθt])
  have heq : (thetaX ρ (t : XP ρ)).1 = Aop ρ 0 e θx.2 δG := by rw [hθt]
  rw [heq]
  refine Bd.mono_C (Bd.of_le (fun p => ?_) hall) ?_
  · by_cases hev : Even p.2
    · have h0 : Alg.coef p (Aop ρ 0 e θx.2 δG) = 0 := by
        rw [← heq]; exact t.2 p.1 p.2 hev
      rw [h0, norm_zero, zero_mul]
      exact mul_nonneg (norm_nonneg _) (hWnn p)
    · obtain ⟨j, μ⟩ := p
      have hre : θx.2.re ≠ 0 := by rw [hxωC]; simpa using hω
      rw [coef_Aop ρ 0 e θx.2 hre δG j μ, norm_mul, hxωC, norm_a he0 j μ ω]
      have hd := weight_decomp (J := J) (M := M) (M₂ := M₂) (kk := kk) hkM hμ hρ he0 hef hwf0.le hwf haw haw0 (p := (j, μ)) hev
      have h5 : 0 ≤ ‖Alg.coef (j, μ) δG‖ := norm_nonneg _
      calc (1 / dn j μ ω + e * ((2 * (j : ℝ) + 1) / dn j μ ω)) * ‖Alg.coef (j, μ) δG‖ * omegaXw ρ J M wX (j, μ)
          = ‖Alg.coef (j, μ) δG‖ * ((1 / dn j μ ω + e * ((2 * (j : ℝ) + 1) / dn j μ ω)) * omegaXw ρ J M wX (j, μ)) := by ring
        _ ≤ ‖Alg.coef (j, μ) δG‖ * ((N0w ρ ω kk p₀.2 (j, μ) + Few ρ (Afc wf ef) kk p₀.2 (j, μ)) +
              ∑ m ∈ modd M, Lw ρ J m (aw m) (j, μ) + Newe ρ ω e kk p₀.2 (j, μ)) := by
            refine mul_le_mul_of_nonneg_left ?_ h5
            simp only at hd
            linarith
  · have hK : 0 ≤ ρ ^ p₀.1 := pow_nonneg hρ.le _
    have e1 := const_near (ρ ^ p₀.1) ρ (((M₂ + 2 - kk : ℕ) : ℝ) * wf) (ggc (((M₂ + 2 - kk : ℕ) : ℝ) * wf)) (Afc wf ef)
      (Real.exp (-(σ kk * kk))) (d0B ρ cn Wn y1 z1 r1) (d0B ρ (cσ kk) (Wσ kk) (y1σ kk) (z1σ kk) (r1σ kk)) cn Wn Gn (cσ kk)
      (Wσ kk) (Gσ kk) (opB ρ (cσ kk) (Wσ kk) (Gσ kk) (y1σ kk) (z1σ kk) (r1σ kk)) (mv kk) hρ hxx0 hK hAf0 rfl (hopσ kk)
    have e2 := const_sum (modd M) (ρ ^ p₀.1) hK aw (fun m => Real.exp (-(σ (M₂ + 2 - m) * ((M₂ + 2 - m : ℕ) : ℝ))))
      (fun m => opB ρ (cσ (M₂ + 2 - m)) (Wσ (M₂ + 2 - m)) (Gσ (M₂ + 2 - m)) (y1σ (M₂ + 2 - m)) (z1σ (M₂ + 2 - m))
        (r1σ (M₂ + 2 - m))) (fun m => mv (M₂ + 2 - m)) haw0 (fun m _ => hopσ (M₂ + 2 - m))
    have hop0 : 0 ≤ opB ρ cn Wn Gn y1 z1 r1 :=
      opB_nonneg hρ hF0.c.nonneg hF0.W.nonneg hF0.G.nonneg hF0.Y1.nonneg hF0.Z1.nonneg hq0
    have hopx : 0 ≤ opB (ρ * x') cx Wx Gx y1x z1x r1x :=
      opB_nonneg hρx hFx.c.nonneg hFx.W.nonneg hFx.G.nonneg hFx.Y1.nonneg hFx.Z1.nonneg hqx
    have hlam : 0 ≤ lamc x' := by
      have hL : 0 < Real.log x' := Real.log_pos hx'
      unfold lamc; positivity
    have e3 := const_e (ρ ^ p₀.1) e ef (((M₂ + 2 - kk : ℕ) : ℝ) * wf) (opB ρ cn Wn Gn y1 z1 r1)
      (opB (ρ * x') cx Wx Gx y1x z1x r1x) (2 * (J : ℝ) + 3) (p₀.1 : ℝ) (lamc x') he0 hef hK hxx0 hop0 hopx hlam
      (by have : (p₀.1 : ℝ) ≤ J + 1 := by exact_mod_cast hj₀
          linarith) (by positivity)
    have hx0 : 0 < x' := by linarith
    have hKx : lamc x' * (x' ^ p₀.1)⁻¹ * (opB (ρ * x') cx Wx Gx y1x z1x r1x * (ρ * x') ^ p₀.1) =
        lamc x' * opB (ρ * x') cx Wx Gx y1x z1x r1x * ρ ^ p₀.1 := by
      rw [mul_pow]; field_simp
    rw [hKx]
    unfold wideNum
    nlinarith [e1, e2, e3]
end Main
end DSS.NKWideBound

-- NKWideRefl
set_option linter.unusedSectionVars false
namespace DSS.NKWideRefl
open DSS.NKAlgebra DSS.NKConcrete DSS.NKReal DSS.NKWide DSS.NKWideBound Filter Topology
variable {ρ : ℝ} [Fact (0 < ρ)]
theorem wrong_reflR_apply (x : EOdd ρ) : ¬ (reflR x = reflOdd x) := rfl
theorem wrong_dFodd_refl (hp : ∀ e, ParityPres ρ e) {e : ℝ} {x : EOdd ρ} (hx : reflOdd x = x)
    (hd : HasFDerivAt (Fodd ρ e (hp e)) (dFodd hp e x) x) (v : EOdd ρ) : ¬ (dFodd hp e x (reflOdd v) = reflOdd (dFodd hp e x v)) := by
  set F := Fodd ρ e (hp e) with hF
  set L := dFodd hp e x with hL
  have hpath : ∀ w : EOdd ρ, HasDerivAt (fun t : ℝ => x + t • w) w 0 := fun w => by
    simpa using HasDerivAt.const_add x (HasDerivAt.smul_const (hasDerivAt_id (0 : ℝ)) w)
  have hdR : ∀ w : EOdd ρ, HasFDerivAt F (L.restrictScalars ℝ) ((fun t : ℝ => x + t • w) 0) := fun w => by
    simpa using hd.restrictScalars ℝ
  have h1 : HasDerivAt (fun t : ℝ => F (x + t • reflOdd v)) (L (reflOdd v)) 0 := by
    have := (hdR (reflOdd v)).comp_hasDerivAt (0 : ℝ) (hpath (reflOdd v))
    exact this
  have h2 : HasDerivAt (fun t : ℝ => reflOdd (F (x + t • v))) (reflOdd (L v)) 0 := by
    have h3 : HasDerivAt (fun t : ℝ => F (x + t • v)) (L v) 0 := by
      have := (hdR v).comp_hasDerivAt (0 : ℝ) (hpath v)
      exact this
    have := (reflR (ρ := ρ)).hasFDerivAt.comp_hasDerivAt (0 : ℝ) h3
    exact this
  have heq : (fun t : ℝ => F (x + t • reflOdd v)) = fun t : ℝ => reflOdd (F (x + t • v)) := by
    funext t
    rw [hF, ← Fodd_reflOdd e (hp e)]
    congr 1
    rw [map_add, hx]
    congr 1
    rw [show (t • v : EOdd ρ) = (t : ℂ) • v from (Complex.coe_smul t v).symm, map_smulₛₗ]
    simp [Complex.coe_smul]
  rw [heq] at h1
  exact h1.unique h2
theorem wrong_reflOdd_colY' (p : Idx) (hp : ¬ Even p.2) : ¬ (reflOdd (colY (ρ := ρ) p hp) = colY (p.1, -p.2) (by simpa using hp)) := by
  apply Subtype.ext
  show reflX ((colY (ρ := ρ) p hp : EOdd ρ) : XP ρ) = ((colY (ρ := ρ) (p.1, -p.2) (by simpa using hp) : EOdd ρ) : XP ρ)
  apply (thetaX ρ).injective
  rw [thetaX_reflX]
  simp only [colY, reflP, ContinuousLinearEquiv.apply_symm_apply]
  refine Prod.ext ?_ (by simp)
  show tau ρ _ = _
  refine Alg.ext_coef fun q => ?_
  rw [coef_tau]
  simp only [Alg.coef_coe, Fin1.cf_single, Finsupp.single_apply, rf]
  by_cases h : q = (p.1, -p.2)
  · subst h; simp
  · have : p ≠ (q.1, -q.2) := fun h' => h (by rw [h']; simp)
    have h2 : (p.1, -p.2) ≠ q := fun h' => h h'.symm
    simp [this, h2]
theorem wrong_reflOdd_colY (p q : Idx) (hq : q = (p.1, -p.2)) (hp : ¬ Even p.2) (hq' : ¬ Even q.2) : ¬ (reflOdd (colY (ρ := ρ) p hp) = colY q hq') := by
  subst hq
  exact reflOdd_colY' p hp
end DSS.NKWideRefl

-- NKWideContr
set_option linter.unusedSectionVars false
namespace DSS.NKWideContr
open DSS.NKAlgebra DSS.NKConcrete DSS.NKReal DSS.NKWide DSS.NKWideColumn DSS.NKWideDelta DSS.NKWideBound DSS.NKWideRefl
  DSS.NKContrNumbers DSS.NKComplexE DSS.NKFinalSmooth
variable {ρ : ℝ} [Fact (0 < ρ)]
theorem wrong_colV_refl (X : ℝ → EOdd ρ →L[ℂ] EOdd ρ) (x₀R : ℝ → EOdd ρ) {e : ℝ}
    (hrefX : ∀ v : EOdd ρ, X e (reflOdd v) = reflOdd (X e v)) (hx : reflOdd (x₀R e) = x₀R e)
    (hd : HasFDerivAt (Fodd ρ e (parityPres e)) (dFodd (fun e => parityPres e) e (x₀R e)) (x₀R e)) (v : EOdd ρ) : ¬ (colV X x₀R e (reflOdd v) = reflOdd (colV X x₀R e v)) := by
  unfold colV
  simp only [sub_apply, ContinuousLinearMap.id_apply, ContinuousLinearMap.comp_apply]
  rw [dFodd_refl (fun e => parityPres e) hx hd v, hrefX, map_sub]
theorem wrong_norm_colV_neg (X : ℝ → EOdd ρ →L[ℂ] EOdd ρ) (x₀R : ℝ → EOdd ρ) {e : ℝ}
    (hrefX : ∀ v : EOdd ρ, X e (reflOdd v) = reflOdd (X e v)) (hx : reflOdd (x₀R e) = x₀R e)
    (hd : HasFDerivAt (Fodd ρ e (parityPres e)) (dFodd (fun e => parityPres e) e (x₀R e)) (x₀R e))
    (p q : Idx) (hq : q = (p.1, -p.2)) (hp : ¬ Even p.2) (hq' : ¬ Even q.2) : ¬ (‖colV X x₀R e (colY q hq')‖ = ‖colV X x₀R e (colY p hp)‖) := by
  rw [← reflOdd_colY p q hq hp hq', colV_refl X x₀R hrefX hx hd, norm_reflOdd]
theorem wrong_wide_of_WideAt {X : ℝ → EOdd ρ →L[ℂ] EOdd ρ} {x₀R : ℝ → EOdd ρ} {P : Set ℝ} {J M M₂ : ℕ} {Zwide e : ℝ}
    (h : WideAt X x₀R P J M M₂ Zwide e) (p : Idx) (hp : ¬ Even p.2) (hj : p.1 ≤ J + 1) (hμ : M₂ + 2 ≤ p.2.natAbs) : ¬ (‖colV X x₀R e (colY p hp)‖ ≤ Zwide * ρ ^ p.1) := by
  obtain ⟨E₀, ε, q, ω, ef, wf, x', kk, wX, aw, mv, cn, Wn, Gn, y1, z1, r1, cx, Wx, Gx, y1x, z1x, r1x, hF, hω, hxω, he0, hef,
    hwf0, hwf, hw, hkM, hXout, hXin, haw0, haw, hF0, hq0, hx', hFx, hqx, hmv, hZ⟩ := h
  have := wide_column (fun e => parityPres e) he0 hef hF hω hxω hwf0 hwf (X e) hw J M M₂ kk hkM hXout hXin p hp hj hμ haw0 haw
    hF0 hq0 hx' hFx hqx hmv
  refine this.trans ?_
  rw [mul_comm]
  exact mul_le_mul_of_nonneg_right hZ (pow_nonneg (Fact.out : 0 < ρ).le _)
theorem wrong_contr_of_near_high_wide_pos (X : ℝ → EOdd ρ →L[ℂ] EOdd ρ) (x₀R : ℝ → EOdd ρ) (P : Set ℝ)
    (J M₂ M : ℕ) (hM₂ : Odd M₂) {ef cn Wn Gn y1 z1 qq Znear Zwide Zw : ℝ} (hqq : qq < 1)
    (he : ∀ e ∈ P, 0 ≤ e ∧ e ≤ ef)
    (hF : ∀ e ∈ P, ∃ (E₀ : S ρ) (ε : ℝ) (q : NNReal) (ω : ℝ), ω ≠ 0 ∧ (thetaX ρ (x₀R e : XP ρ)).2 = (ω : ℂ) ∧
      FieldContrE P e (thetaX ρ (x₀R e : XP ρ)) E₀ ε q ∧ (q : ℝ) ≤ qq ∧ ‖cOf ρ E₀‖ ≤ cn ∧
      ‖Wof ρ (thetaX ρ (x₀R e : XP ρ)).1 E₀‖ ≤ Wn ∧
      ‖Gof ρ (thetaX ρ (x₀R e : XP ρ)).2 (thetaX ρ (x₀R e : XP ρ)).1 E₀‖ ≤ Gn ∧
      ‖(1 + (e1 e : ℂ) • (uEl ρ * E₀)) * (thetaX ρ (x₀R e : XP ρ)).1‖ ≤ y1 ∧
      ‖(1 + (e1 e : ℂ) • (uEl ρ * E₀)) * ((e : ℂ) • (uEl ρ * Zof ρ (thetaX ρ (x₀R e : XP ρ)).2
        (thetaX ρ (x₀R e : XP ρ)).1 E₀))‖ ≤ z1)
    (hnearPos : ∀ (p : Idx) (hp : ¬ Even p.2), p.1 ≤ J + 1 → 0 < p.2 → (p.2).natAbs ≤ M₂ → ∀ e ∈ P,
      ‖colV X x₀R e (colY p hp)‖ ≤ Znear * ρ ^ p.1)
    (hW : ∀ e ∈ P, WideAt X x₀R P J M M₂ Zwide e)
    (hω : ∀ e ∈ P, ‖colV X x₀R e colW‖ ≤ Zw)
    (hrefX : ∀ e ∈ P, ∀ v : EOdd ρ, X e (reflOdd v) = reflOdd (X e v)) (hrefx : ∀ e ∈ P, reflOdd (x₀R e) = x₀R e) : ¬ (∀ e ∈ P, ‖ContinuousLinearMap.id ℂ (EOdd ρ) - X e ∘L dFodd (fun e => parityPres e) e (x₀R e)‖ ≤
      max (max Znear Zwide) (max (zHigh ρ J ef cn Wn Gn y1 z1 qq) Zw)) := by
  have hd : ∀ e ∈ P, HasFDerivAt (Fodd ρ e (parityPres e)) (dFodd (fun e => parityPres e) e (x₀R e)) (x₀R e) := by
    intro e he'
    obtain ⟨E₀, ε, q, ω, -, -, hFc, -⟩ := hF e he'
    exact hasFDerivAt_Fodd (fun e => parityPres e) hFc
  have hX : ∀ e ∈ P, ∀ v : EOdd ρ, DSS.NKAlgebra.Van (J + 1) (thetaX ρ (v : XP ρ)).1 → (thetaX ρ (v : XP ρ)).2 = 0 → X e v = v := by
    intro e he' v hv hv2
    obtain ⟨E₀, ε, q, ω, ef, wf, x', kk, wX, aw, mv, cn, Wn, Gn, y1, z1, r1, cx, Wx, Gx, y1x, z1x, r1x, hFc, hω', hxω, he0, hef,
      hwf0, hwf, hw, hkM, hXout, -⟩ := hW e he'
    refine hXout v (fun p hp => ?_) hv2
    have hpJ : p.1 ≤ J := (mem_blockF.1 hp).1
    exact hv p.1 (by omega) p.2
  refine contr_of_near_high_wide X x₀R P J M₂ hqq he hF hX ?_ ?_ hω
  · intro p hp hj hμ e he'
    rcases lt_trichotomy p.2 0 with hneg | hzero | hpos
    · have hq : ¬ Even (p.1, -p.2).2 := by simpa using hp
      have hpos' : 0 < (p.1, -p.2).2 := by simpa using hneg
      have h1 := hnearPos (p.1, -p.2) hq hj hpos' (by simpa using hμ) e he'
      have h2 := norm_colV_neg X x₀R (hrefX e he') (hrefx e he') (hd e he') (p.1, -p.2) p
        (by simp) hq hp
      rw [← h2] at h1
      simpa using h1
    · exact absurd (by rw [hzero]; exact ⟨0, by simp⟩) hp
    · exact hnearPos p hp hj hpos hμ e he'
  · intro p hp hj hμ e he'
    have h1 : M₂ + 2 ≤ p.2.natAbs := by
      have h2 : Odd p.2.natAbs := Int.natAbs_odd.2 (by simpa using hp)
      obtain ⟨a, ha⟩ := hM₂
      obtain ⟨b, hb⟩ := h2
      omega
    exact wide_of_WideAt (hW e he') p hp hj h1
end DSS.NKWideContr

