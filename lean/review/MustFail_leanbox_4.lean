import DSS.NKBoxLocal
import DSS.NKBoxCover
import DSS.NKBoxShift
import DSS.NKBoxAllow
import DSS.NKHoloFix
import DSS.NKComplexE
import DSS.NKComplexCol
import DSS.NKColumnBound
import DSS.NKColumnProg
import DSS.NKContrNumbers
import DSS.NKHigh
import DSS.NKLipT

/-!
#1329 (leanbox, proof/FORMAL.md rows 76 to 78): for every theorem of `DSS/NKContrNumbers.lean`, `DSS/NKHigh.lean`, `DSS/NKLipT.lean`, a copy `wrong_<name>` whose
conclusion `P` is replaced by `¬ P`, under the proof script of the true theorem. This file must NOT compile.
From `lean/`:

    lake env lean review/MustFail_leanbox_4.lean     -- exit 1, with 29 errors

Made by `review/make_mustfail_leanbox.py` from the sources.
-/

-- NKContrNumbers
set_option linter.unusedSectionVars false
namespace DSS.NKContrNumbers
open Metric Set DSS.NKCheb DSS.NKNodes DSS.NKBoxCover DSS.NKBoxAllow DSS.NKAlgebra DSS.NKConcrete DSS.NKReal DSS.NKComplexE
  DSS.NKComplexCol DSS.NKColumnBound DSS.NKColumnProg
variable {ρ : ℝ} [Fact (0 < ρ)]
theorem wrong_unit_col_bound {N₀ : ℕ} {x₀ : ℂ → S ρ × ℂ} {E₁ : S ρ} {ε₁ q R' : ℝ} {ϱ c h : ℝ} (hϱ : 1 < ϱ) (hh : 0 < h)
    (hC : CNums N₀ (Ue ϱ c h) x₀ E₁ ε₁ q R') {Xh : ℂ → XP ρ →L[ℂ] XP ρ} (hX : DifferentiableOn ℂ Xh (Ell ϱ))
    (X : ℝ → EOdd ρ →L[ℂ] EOdd ρ) (x₀R : ℝ → EOdd ρ) (v : EOdd ρ) {N d : ℕ} (hN : 1 ≤ N) (hN1 : N ≤ 1000)
    (hdN : d < N) (hd1 : 1 ≤ d) {B most τ c₀ ε : ℝ}
    (hB : ∀ w ∈ Ell ϱ, ‖fcol ρ N₀ E₁ ε₁ Xh c h x₀ (thetaX ρ (v : XP ρ)) w‖ ≤ B)
    (hτ : ∀ x : ℝ, |x| ≤ 1 → ‖((colV X x₀R (c + h * x) v : EOdd ρ) : XP ρ) -
      fcol ρ N₀ E₁ ε₁ Xh c h x₀ (thetaX ρ (v : XP ρ)) (x : ℂ)‖ ≤ τ)
    (hnode : ∀ j < N, ‖((colV X x₀R (c + h * rnode N j) v : EOdd ρ) : XP ρ)‖ ≤ most) (hc0 : 0 < c₀)
    (hc : c₀ + d * N * (2 : ℝ) ^ (-30 : ℤ) ≤ ezFactor N d) (hε : 2 * B * (ϱ⁻¹) ^ d / (ϱ - 1) ≤ ε) {x : ℝ} (hx : |x| ≤ 1) : ¬ (‖colV X x₀R (c + h * x) v‖ ≤ (most + τ + ε) / c₀ + ε + τ) :=
  column_bound_prog_real hϱ hh hC hX (thetaX ρ (v : XP ρ)) hN hN1 hdN hd1 hB
    (fun x : ℝ => ((colV X x₀R (c + h * x) v : EOdd ρ) : XP ρ)) hτ hnode hc0 hc hε hx
theorem wrong_contr_of_numbers (X : ℝ → EOdd ρ →L[ℂ] EOdd ρ) (x₀R : ℝ → EOdd ρ) (P : Set ℝ) (Near : Set Idx)
    {Znear Zfar Zw : ℝ}
    (hnear : ∀ (p : Idx) (hp : ¬ Even p.2), p ∈ Near → ∀ e ∈ P, ‖colV X x₀R e (colY p hp)‖ ≤ Znear * ρ ^ p.1)
    (hfar : ∀ (p : Idx) (hp : ¬ Even p.2), p ∉ Near → ∀ e ∈ P, ‖colV X x₀R e (colY p hp)‖ ≤ Zfar * ρ ^ p.1)
    (hω : ∀ e ∈ P, ‖colV X x₀R e colW‖ ≤ Zw) : ¬ (∀ e ∈ P, ‖ContinuousLinearMap.id ℂ (EOdd ρ) - X e ∘L dFodd (fun e => parityPres e) e (x₀R e)‖ ≤
      max (max Znear Zfar) Zw) := by
  intro e he
  have hρ : ∀ p : Idx, 0 < ρ ^ p.1 := fun p => pow_pos (Fact.out (p := 0 < ρ)) _
  have hZw : 0 ≤ Zw := (norm_nonneg _).trans (hω e he)
  refine contr_of_columns (X e) (dFodd (fun e => parityPres e) e (x₀R e)) ((hZw.trans (le_max_right _ _))) (fun p hp => ?_)
    (hω e he |>.trans (le_trans (le_max_right _ _) le_rfl))
  by_cases hn : p ∈ Near
  · exact (hnear p hp hn e he).trans (mul_le_mul_of_nonneg_right ((le_max_left _ _).trans (le_max_left _ _)) (hρ p).le)
  · exact (hfar p hp hn e he).trans (mul_le_mul_of_nonneg_right ((le_max_right _ _).trans (le_max_left _ _)) (hρ p).le)
theorem wrong_contr_of_near_high_wide (X : ℝ → EOdd ρ →L[ℂ] EOdd ρ) (x₀R : ℝ → EOdd ρ) (P : Set ℝ)
    (J M₂ : ℕ) {ef cn Wn Gn y1 z1 qq Znear Zwide Zw : ℝ} (hqq : qq < 1)
    (he : ∀ e ∈ P, 0 ≤ e ∧ e ≤ ef)
    (hF : ∀ e ∈ P, ∃ (E₀ : S ρ) (ε : ℝ) (q : NNReal) (ω : ℝ), ω ≠ 0 ∧ (thetaX ρ (x₀R e : XP ρ)).2 = (ω : ℂ) ∧
      FieldContrE P e (thetaX ρ (x₀R e : XP ρ)) E₀ ε q ∧ (q : ℝ) ≤ qq ∧ ‖cOf ρ E₀‖ ≤ cn ∧
      ‖Wof ρ (thetaX ρ (x₀R e : XP ρ)).1 E₀‖ ≤ Wn ∧
      ‖Gof ρ (thetaX ρ (x₀R e : XP ρ)).2 (thetaX ρ (x₀R e : XP ρ)).1 E₀‖ ≤ Gn ∧
      ‖(1 + (e1 e : ℂ) • (uEl ρ * E₀)) * (thetaX ρ (x₀R e : XP ρ)).1‖ ≤ y1 ∧
      ‖(1 + (e1 e : ℂ) • (uEl ρ * E₀)) * ((e : ℂ) • (uEl ρ * Zof ρ (thetaX ρ (x₀R e : XP ρ)).2
        (thetaX ρ (x₀R e : XP ρ)).1 E₀))‖ ≤ z1)
    (hX : ∀ e ∈ P, ∀ v : EOdd ρ, DSS.NKAlgebra.Van (J + 1) (thetaX ρ (v : XP ρ)).1 → (thetaX ρ (v : XP ρ)).2 = 0 → X e v = v)
    (hnear : ∀ (p : Idx) (hp : ¬ Even p.2), p.1 ≤ J + 1 → (p.2).natAbs ≤ M₂ → ∀ e ∈ P,
      ‖colV X x₀R e (colY p hp)‖ ≤ Znear * ρ ^ p.1)
    (hwide : ∀ (p : Idx) (hp : ¬ Even p.2), p.1 ≤ J + 1 → M₂ < (p.2).natAbs → ∀ e ∈ P,
      ‖colV X x₀R e (colY p hp)‖ ≤ Zwide * ρ ^ p.1)
    (hω : ∀ e ∈ P, ‖colV X x₀R e colW‖ ≤ Zw) : ¬ (∀ e ∈ P, ‖ContinuousLinearMap.id ℂ (EOdd ρ) - X e ∘L dFodd (fun e => parityPres e) e (x₀R e)‖ ≤
      max (max Znear Zwide) (max (zHigh ρ J ef cn Wn Gn y1 z1 qq) Zw)) := by
  have hρ : 0 < ρ := Fact.out
  have hnear' : ∀ (p : Idx) (hp : ¬ Even p.2), p ∈ {p : Idx | p.1 ≤ J + 1} → ∀ e ∈ P,
      ‖colV X x₀R e (colY p hp)‖ ≤ max Znear Zwide * ρ ^ p.1 := by
    intro p hp hpJ e he'
    have hpJ' : p.1 ≤ J + 1 := hpJ
    have hρp : 0 ≤ ρ ^ p.1 := (pow_pos hρ _).le
    by_cases hm : (p.2).natAbs ≤ M₂
    · exact (hnear p hp hpJ' hm e he').trans (mul_le_mul_of_nonneg_right (le_max_left _ _) hρp)
    · exact (hwide p hp hpJ' (by omega) e he').trans (mul_le_mul_of_nonneg_right (le_max_right _ _) hρp)
  have hfar' : ∀ (p : Idx) (hp : ¬ Even p.2), p ∉ {p : Idx | p.1 ≤ J + 1} → ∀ e ∈ P,
      ‖colV X x₀R e (colY p hp)‖ ≤ zHigh ρ J ef cn Wn Gn y1 z1 qq * ρ ^ p.1 := by
    intro p hp hpJ e he'
    have hpJ' : J + 2 ≤ p.1 := by
      have : ¬ p.1 ≤ J + 1 := hpJ
      omega
    obtain ⟨E₀, ε, q, ω, hω0, hxω, hFc, hq, hc, hW, hG, hy, hz⟩ := hF e he'
    have hk : DSS.NKAlgebra.Van (J + 1 + 1) (thetaX ρ ((colY p hp : EOdd ρ) : XP ρ)).1 := by
      intro j hj μ
      have : p ≠ (j, μ) := fun h => by
        have h1 := congrArg Prod.fst h
        simp only at h1
        omega
      simp only [colY, ContinuousLinearEquiv.apply_symm_apply, Alg.coef_coe, Fin1.cf_single, Finsupp.single_apply]
      simp [this]
    have hk2 : (thetaX ρ ((colY p hp : EOdd ρ) : XP ρ)).2 = 0 := by
      simp [colY]
    have h1 := DSS.NKHigh.high_column_nums (fun e => parityPres e) (he e he').1 hFc hω0 hxω (X e) (m := J + 1) (hX e he') (colY p hp) hk hk2
      hc hW hG hy hz
    have hnk : ‖(thetaX ρ ((colY p hp : EOdd ρ) : XP ρ)).1‖ = ρ ^ p.1 := by
      have h2 := norm_colY (ρ := ρ) p hp
      have h3 : ‖(colY p hp : EOdd ρ)‖ = ‖((colY p hp : EOdd ρ) : XP ρ)‖ := rfl
      rw [h3, norm_XP, hk2, norm_zero, add_zero] at h2
      exact h2
    rw [hnk] at h1
    refine h1.trans (mul_le_mul_of_nonneg_right ?_ (pow_pos hρ _).le)
    unfold zHigh
    have hqnn : (0 : ℝ) ≤ q := q.2
    have hq1 : (q : ℝ) < 1 := hFc.toFieldContr.q_lt
    have hcn : 0 ≤ cn := (norm_nonneg _).trans hc
    have hWn : 0 ≤ Wn := (norm_nonneg _).trans hW
    have hGn : 0 ≤ Gn := (norm_nonneg _).trans hG
    have hy0 : 0 ≤ y1 := (norm_nonneg _).trans hy
    have hz0 : 0 ≤ z1 := (norm_nonneg _).trans hz
    have hd : (y1 + z1 * cn / ρ) / (1 - (q : ℝ)) ≤ (y1 + z1 * cn / ρ) / (1 - qq) :=
      div_le_div_of_nonneg_left (by positivity) (by linarith) (by linarith)
    have hee := (he e he').2
    have he0 := (he e he').1
    push_cast
    have hJ0 : (0 : ℝ) ≤ 1 / (2 * ((J : ℝ) + 1) + 1) := by positivity
    refine mul_le_mul (add_le_add le_rfl hee) (add_le_add le_rfl ?_) ?_ (by linarith)
    · exact div_le_div_of_nonneg_right (mul_le_mul_of_nonneg_right hd (by positivity)) (by positivity)
    · have : 0 ≤ (y1 + z1 * cn / ρ) / (1 - (q : ℝ)) := by
        have : 0 < 1 - (q : ℝ) := by linarith
        positivity
      positivity
  have := contr_of_numbers X x₀R P {p : Idx | p.1 ≤ J + 1} (Znear := max Znear Zwide)
    (Zfar := zHigh ρ J ef cn Wn Gn y1 z1 qq) (Zw := Zw) hnear' hfar' hω
  intro e he'
  refine (this e he').trans ?_
  simp only [max_assoc]; exact le_rfl
end DSS.NKContrNumbers

-- NKHigh
set_option linter.unusedSectionVars false
namespace DSS.NKHigh
open DSS.NKAlgebra
variable {ρ : ℝ} [Fact (0 < ρ)]
namespace Van
theorem wrong_Phi_subY (e : ℝ) (ω : ℂ) (E : S ρ) {n : ℕ} {Y Y' : S ρ} (h : Van n (Y - Y')) : ¬ (Van n (Phi ρ e ω Y E - Phi ρ e ω Y' E)) := by
  rcases n with _ | m
  · exact Van.zero_order _
  have hW : Van (m + 1) (Wof ρ Y E - Wof ρ Y' E) := by
    unfold Wof; rw [← mul_sub]; exact Van.mul _ h
  have hZ : Van m (Zof ρ ω Y E - Zof ρ ω Y' E) := by
    unfold Zof; rw [← map_sub]; exact Van.Bop ω hW
  have hZ2 : Van m (Zof ρ ω Y E * Zof ρ ω Y E - Zof ρ ω Y' E * Zof ρ ω Y' E) := by
    have : Zof ρ ω Y E * Zof ρ ω Y E - Zof ρ ω Y' E * Zof ρ ω Y' E =
        (Zof ρ ω Y E + Zof ρ ω Y' E) * (Zof ρ ω Y E - Zof ρ ω Y' E) := by ring
    rw [this]; exact Van.mul _ hZ
  have hY2 : Van (m + 1) (Y * Y - Y' * Y') := by
    have : Y * Y - Y' * Y' = (Y + Y') * (Y - Y') := by ring
    rw [this]; exact Van.mul _ h
  have hP : Van (m + 1) (Pof ρ e ω Y E - Pof ρ e ω Y' E) := by
    have : Pof ρ e ω Y E - Pof ρ e ω Y' E = (1 / 2 : ℂ) • ((Y * Y - Y' * Y') +
        (e : ℂ) • (uEl ρ * (Zof ρ ω Y E * Zof ρ ω Y E - Zof ρ ω Y' E * Zof ρ ω Y' E))) := by
      unfold Pof; rw [mul_sub]; module
    rw [this]
    exact (hY2.add ((Van.uEl_mul hZ2).smul _)).smul _
  have hQ : Van (m + 1) (uEl ρ * (E * (Pof ρ e ω Y E - E) - E * (Pof ρ e ω Y' E - E))) := by
    have : E * (Pof ρ e ω Y E - E) - E * (Pof ρ e ω Y' E - E) = E * (Pof ρ e ω Y E - Pof ρ e ω Y' E) := by ring
    rw [this]
    exact (Van.uEl_mul (Van.mul E hP)).mono (Nat.le_succ _)
  have : Phi ρ e ω Y E - Phi ρ e ω Y' E = Hop ρ 0 e ((Pof ρ e ω Y E - Pof ρ e ω Y' E) +
      (e1 e : ℂ) • (uEl ρ * (E * (Pof ρ e ω Y E - E) - E * (Pof ρ e ω Y' E - E)))) := by
    unfold Phi; rw [← map_sub]; congr 1; simp only [mul_sub, smul_sub]; abel
  rw [this]
  exact Van.diagA _ (hP.add (hQ.smul _))
end Van
section Deriv
open Filter Topology Metric
theorem wrong_deriv_mem_of_diff {X F : Type*} [NormedAddCommGroup X] [NormedSpace ℂ X] [NormedAddCommGroup F] [NormedSpace ℂ F]
    {V : Submodule ℂ F} (hV : IsClosed (V : Set F)) {g : X → F} {D : X →L[ℂ] F} {x v : X} (hg : HasFDerivAt g D x)
    (hmem : ∀ t : ℂ, g (x + t • v) - g x ∈ V) : ¬ (D v ∈ V) := by
  have hd : HasDerivAt (fun t : ℂ => g (x + t • v)) (D v) 0 := by
    have h1 : HasDerivAt (fun t : ℂ => x + t • v) v 0 := by
      simpa using HasDerivAt.const_add x (HasDerivAt.smul_const (hasDerivAt_id (0 : ℂ)) v)
    have h2 : HasFDerivAt g D ((fun t : ℂ => x + t • v) 0) := by simpa using hg
    exact h2.comp_hasDerivAt (0 : ℂ) h1
  have hs := (hasDerivAt_iff_tendsto_slope.1 hd)
  have hm : ∀ᶠ t in 𝓝[≠] (0 : ℂ), slope (fun t : ℂ => g (x + t • v)) 0 t ∈ V := by
    filter_upwards [self_mem_nhdsWithin] with t ht
    rw [slope_def_module]
    refine V.smul_mem _ ?_
    simpa using hmem t
  exact hV.mem_of_tendsto hs hm
end Deriv
section DE
open Filter Topology Metric
theorem wrong_neumann_mem {F : Type*} [NormedAddCommGroup F] [NormedSpace ℂ F] [CompleteSpace F] {V : Submodule ℂ F}
    (hV : IsClosed (V : Set F)) {A : F →L[ℂ] F} {q : ℝ} (hAq : ‖A‖ ≤ q) (hq0 : 0 ≤ q) (hq : q < 1)
    (hA : ∀ v ∈ V, A v ∈ V) {b v : F} (hb : b ∈ V) (hv : v = A v + b) : ¬ (v ∈ V) := by
  have hsum : ∀ N : ℕ, v = (∑ i ∈ Finset.range N, (A ^ i) b) + (A ^ N) v := by
    intro N
    induction N with
    | zero => simp
    | succ N ih =>
      have e1 : (A ^ N) v = (A ^ (N + 1)) v + (A ^ N) b := by
        have : (A ^ (N + 1)) v = (A ^ N) (A v) := by rw [pow_succ]; rfl
        rw [this, ← map_add, ← hv]
      rw [Finset.sum_range_succ]
      nth_rewrite 1 [ih]
      rw [e1]; abel
  have hpart : ∀ N : ℕ, (∑ i ∈ Finset.range N, (A ^ i) b) ∈ V := by
    intro N
    induction N with
    | zero => simp
    | succ N ih =>
      rw [Finset.sum_range_succ]
      refine V.add_mem ih ?_
      have : ∀ i : ℕ, (A ^ i) b ∈ V := by
        intro i
        induction i with
        | zero => simpa using hb
        | succ i ih' => rw [pow_succ']; exact hA _ ih'
      exact this N
  have hlim : Tendsto (fun N : ℕ => ∑ i ∈ Finset.range N, (A ^ i) b) atTop (𝓝 v) := by
    have hbd : ∀ N : ℕ, ‖(A ^ N) v‖ ≤ q ^ N * ‖v‖ := by
      intro N
      induction N with
      | zero => simp
      | succ N ih =>
        have : (A ^ (N + 1)) v = A ((A ^ N) v) := by rw [pow_succ']; rfl
        rw [this, pow_succ']
        calc ‖A ((A ^ N) v)‖ ≤ ‖A‖ * ‖(A ^ N) v‖ := A.le_opNorm _
          _ ≤ q * (q ^ N * ‖v‖) := mul_le_mul hAq ih (norm_nonneg _) hq0
          _ = q * q ^ N * ‖v‖ := by ring
    have h1 : Tendsto (fun N : ℕ => (A ^ N) v) atTop (𝓝 0) :=
      squeeze_zero_norm hbd (by simpa using (tendsto_pow_atTop_nhds_zero_of_lt_one hq0 hq).mul_const ‖v‖)
    have h2 : Tendsto (fun N : ℕ => v - (A ^ N) v) atTop (𝓝 v) := by simpa using tendsto_const_nhds.sub h1
    exact h2.congr fun N => sub_eq_of_eq_add (hsum N)
  exact hV.mem_of_tendsto hlim (Eventually.of_forall hpart)
theorem wrong_dE_van {e : ℝ} {x₀ : S ρ × ℂ} {E₀ : S ρ} {ε : ℝ} {q : NNReal} (h : FieldContr e x₀ E₀ ε q)
    {L : S ρ × ℂ →L[ℂ] S ρ}
    (hLeq : ∀ k, L k - fderiv ℂ (PhiJ ρ e) (E₀, x₀) (L k, 0) = fderiv ℂ (PhiJ ρ e) (E₀, x₀) (0, k)) {n : ℕ}
    {k : S ρ × ℂ} (hk : Van n k.1) (hk2 : k.2 = 0) : ¬ (Van n (L k)) := by
  have hdiff := differentiableAt_PhiJ (ρ := ρ) e (E₀, x₀) h.re
  set D := fderiv ℂ (PhiJ ρ e) (E₀, x₀) with hD
  set A : S ρ →L[ℂ] S ρ := D.comp (ContinuousLinearMap.inl ℂ (S ρ) (S ρ × ℂ)) with hA
  have hAE : HasFDerivAt (fun E => PhiJ ρ e (E, x₀)) A E₀ :=
    HasFDerivAt.comp (g := PhiJ ρ e) E₀ hdiff.hasFDerivAt ((hasFDerivAt_id E₀).prodMk (hasFDerivAt_const x₀ E₀))
  have hAq : ‖A‖ ≤ q := hAE.le_of_lipschitzOn (closedBall_mem_nhds E₀ h.ε_pos) h.contr.self_of_nhds.2
  have hAV : ∀ w ∈ vanSub ρ n, A w ∈ vanSub ρ n := by
    intro w hw
    refine deriv_mem_of_diff (V := vanSub ρ n) (van_closed n) hAE (fun t => ?_)
    have : Van n ((E₀ + t • w) - E₀) := by
      have : (E₀ + t • w) - E₀ = t • w := by abel
      rw [this]; exact Van.smul t hw
    exact (Van.Phi_sub e x₀.2 x₀.1 this).mono (Nat.le_succ n)
  have hbE : HasFDerivAt (fun y : S ρ × ℂ => PhiJ ρ e (E₀, y)) (D.comp (ContinuousLinearMap.inr ℂ (S ρ) (S ρ × ℂ))) x₀ :=
    HasFDerivAt.comp (g := PhiJ ρ e) x₀ hdiff.hasFDerivAt ((hasFDerivAt_const E₀ x₀).prodMk (hasFDerivAt_id x₀))
  have hb : D (0, k) ∈ vanSub ρ n := by
    have := deriv_mem_of_diff (V := vanSub ρ n) (van_closed n) hbE (v := k) (fun t => ?_)
    · simpa using this
    · have h1 : Van n ((x₀ + t • k).1 - x₀.1) := by
        have : (x₀ + t • k).1 - x₀.1 = t • k.1 := by simp
        rw [this]; exact Van.smul t hk
      have h2 : (x₀ + t • k).2 = x₀.2 := by simp [hk2]
      show Phi ρ e (x₀ + t • k).2 (x₀ + t • k).1 E₀ - Phi ρ e x₀.2 x₀.1 E₀ ∈ vanSub ρ n
      rw [h2]
      exact Van.Phi_subY e x₀.2 E₀ h1
  have hv : L k = A (L k) + D (0, k) := by
    have := hLeq k
    rw [hA]; simp only [ContinuousLinearMap.comp_apply, ContinuousLinearMap.inl_apply]
    rw [← this]; abel
  exact neumann_mem (V := vanSub ρ n) (van_closed n) hAq q.2 (by exact_mod_cast h.q_lt) hAV hb hv
end DE
section Tail
open Complex
theorem wrong_norm_le_of_coef_le {f g : S ρ} {C : ℝ} (h : ∀ p, ‖Alg.coef p g‖ ≤ C * ‖Alg.coef p f‖) : ¬ (‖g‖ ≤ C * ‖f‖) := by
  rw [Alg.norm_eq_tsum g, Alg.norm_eq_tsum f, ← tsum_mul_left]
  refine Summable.tsum_le_tsum (fun p => ?_) (Alg.summable_coef g) ((Alg.summable_coef f).mul_left C)
  calc ‖Alg.coef p g‖ * wt ρ 0 p ≤ (C * ‖Alg.coef p f‖) * wt ρ 0 p :=
        mul_le_mul_of_nonneg_right (h p) (Weight.pos (w := wt ρ 0) p).le
    _ = C * (‖Alg.coef p f‖ * wt ρ 0 p) := by ring
theorem wrong_norm_Aop_van {e : ℝ} (he : 0 ≤ e) {ω : ℝ} (hω : ω ≠ 0) {n : ℕ} {f : S ρ} (hf : Van n f) : ¬ (‖Aop ρ 0 e (ω : ℂ) f‖ ≤ (1 / (2 * (n : ℝ) + 1) + e) * ‖f‖) := by
  refine norm_le_of_coef_le fun ⟨j, μ⟩ => ?_
  have hre : ((ω : ℂ)).re ≠ 0 := by simpa using hω
  rw [coef_Aop ρ 0 e (ω : ℂ) hre f j μ]
  by_cases hj : j < n
  · rw [hf j hj μ]; simp
  · push Not at hj
    have hj1 : (0 : ℝ) < 2 * (j : ℝ) + 1 := by positivity
    have hden : (2 * (j : ℝ) + 1) ≤ ‖((2 * j + 1 : ℂ) + I * μ * (ω : ℂ))‖ := by
      have := Complex.abs_re_le_norm ((2 * j + 1 : ℂ) + I * μ * (ω : ℂ))
      have hr : ((2 * j + 1 : ℂ) + I * μ * (ω : ℂ)).re = 2 * (j : ℝ) + 1 := by
        simp [Complex.mul_re, Complex.mul_im]
      rw [hr, abs_of_pos hj1] at this
      exact this
    have hnum : ‖(1 + (e : ℂ) * (2 * j + 1))‖ = 1 + e * (2 * (j : ℝ) + 1) := by
      have : (1 + (e : ℂ) * (2 * j + 1)) = ((1 + e * (2 * (j : ℝ) + 1) : ℝ) : ℂ) := by push_cast; ring
      rw [this, Complex.norm_real, Real.norm_eq_abs, abs_of_nonneg (by positivity)]
    rw [norm_mul, norm_div, hnum]
    have h1 : (1 + e * (2 * (j : ℝ) + 1)) / ‖((2 * j + 1 : ℂ) + I * μ * (ω : ℂ))‖ ≤ 1 / (2 * (n : ℝ) + 1) + e := by
      calc (1 + e * (2 * (j : ℝ) + 1)) / ‖((2 * j + 1 : ℂ) + I * μ * (ω : ℂ))‖ ≤ (1 + e * (2 * (j : ℝ) + 1)) / (2 * (j : ℝ) + 1) :=
            div_le_div_of_nonneg_left (by positivity) hj1 hden
        _ = 1 / (2 * (j : ℝ) + 1) + e := by field_simp
        _ ≤ 1 / (2 * (n : ℝ) + 1) + e := by
            have : (n : ℝ) ≤ j := by exact_mod_cast hj
            have hn1 : (0 : ℝ) < 2 * (n : ℝ) + 1 := by positivity
            have := one_div_le_one_div_of_le hn1 (by linarith : 2 * (n : ℝ) + 1 ≤ 2 * (j : ℝ) + 1)
            linarith
    exact mul_le_mul_of_nonneg_right h1 (norm_nonneg _)
theorem wrong_norm_integ_van {n : ℕ} {f : S ρ} (hf : Van n f) : ¬ (‖integ ρ 0 f‖ ≤ ρ / ((n : ℝ) + 1) * ‖f‖) := by
  have hρ : 0 < ρ := Fact.out
  set t' : Idx → ℂ := fun p => if n ≤ p.1 then tI p else 0 with ht'
  have hb : ∀ p : Idx, ‖t' p‖ * wt ρ 0 ((fun p : Idx => (p.1 + 1, p.2)) p) ≤ ρ / ((n : ℝ) + 1) * wt ρ 0 p := by
    intro p
    have hw := Weight.pos (w := wt ρ 0) p
    simp only [ht']
    by_cases hp : n ≤ p.1
    · simp only [hp, ite_true]
      rw [wt_succ]
      have h1 : ‖tI p‖ ≤ 1 / ((n : ℝ) + 1) := by
        unfold tI
        rw [norm_div, norm_one]
        have : (n : ℝ) ≤ p.1 := by exact_mod_cast hp
        have hc : ‖((p.1 : ℂ) + 1)‖ = (p.1 : ℝ) + 1 := by
          have : ((p.1 : ℂ) + 1) = (((p.1 : ℝ) + 1 : ℝ) : ℂ) := by push_cast; ring
          rw [this, Complex.norm_real, Real.norm_eq_abs, abs_of_nonneg (by positivity)]
        rw [hc]
        exact one_div_le_one_div_of_le (by positivity) (by linarith)
      calc ‖tI p‖ * (ρ * wt ρ 0 p) ≤ 1 / ((n : ℝ) + 1) * (ρ * wt ρ 0 p) :=
            mul_le_mul_of_nonneg_right h1 (by positivity)
        _ = ρ / ((n : ℝ) + 1) * wt ρ 0 p := by ring
    · simp only [hp, ite_false]; simp; positivity
  have heq : integ ρ 0 f = Alg.opA (fun p : Idx => (p.1 + 1, p.2)) t' hb f := by
    refine Alg.ext_coef fun ⟨j', μ⟩ => ?_
    rcases j' with _ | j
    · rw [coef_integ_zero]
      exact (Alg.coef_opA_of_zero (fun p : Idx => (p.1 + 1, p.2)) t' hb (0, μ) (fun p h => by
        simp [Prod.ext_iff] at h) f).symm
    · rw [coef_integ]
      have := Alg.coef_opA_of_unique (fun p : Idx => (p.1 + 1, p.2)) t' hb (j, μ)
        (fun p' h _ => by simpa [Prod.ext_iff] using h) f
      rw [show (j + 1, μ) = (fun p : Idx => (p.1 + 1, p.2)) (j, μ) from rfl, this]
      by_cases hj : n ≤ j
      · simp [ht', hj, tI]
      · rw [hf j (by omega) μ]; simp
  rw [heq]
  exact (ContinuousLinearMap.le_opNorm _ f).trans (mul_le_mul_of_nonneg_right (Alg.opNorm_opA_le _ _ hb) (norm_nonneg _))
end Tail
section Core
theorem wrong_deltaG_van {ω : ℂ} {m : ℕ} {Y E₀ k₁ d' : S ρ} (hk : Van (m + 1) k₁) (hd : Van (m + 1) d') : ¬ (Van m (deltaG ω Y E₀ k₁ d')) := by
  have hI : Van (m + 2) ((1 / 2 : ℂ) • integ ρ 0 d') := (Van.integ hd).smul _
  have hδc : Van (m + 2) (cOf ρ E₀ * ((1 / 2 : ℂ) • integ ρ 0 d')) := Van.mul _ hI
  have hW1 : Van (m + 1) (cOf ρ E₀ * ((1 / 2 : ℂ) • integ ρ 0 d') * Y) := by
    have h1 := Van.mono (Nat.le_succ (m + 1)) (Van.mul Y hδc)
    rwa [mul_comm Y] at h1
  have hW : Van (m + 1) (cOf ρ E₀ * ((1 / 2 : ℂ) • integ ρ 0 d') * Y + cOf ρ E₀ * k₁) :=
    hW1.add (Van.mul _ hk)
  have hZ : Van m (Bop ρ 0 ω (cOf ρ E₀ * ((1 / 2 : ℂ) • integ ρ 0 d') * Y + cOf ρ E₀ * k₁)) := Van.Bop ω hW
  have hG1 : Van m (cOf ρ E₀ * ((1 / 2 : ℂ) • integ ρ 0 d') * Zof ρ ω Y E₀) := by
    have h1 := Van.mono (by omega : m ≤ m + 2) (Van.mul (Zof ρ ω Y E₀) hδc)
    rwa [mul_comm (Zof ρ ω Y E₀)] at h1
  exact hG1.add (Van.mul _ hZ)
theorem wrong_high_core {e : ℝ} (he : 0 ≤ e) {ω : ℝ} (hω : ω ≠ 0) {m : ℕ} {Y E₀ k₁ d' : S ρ} (hk : Van (m + 1) k₁)
    (hd : Van (m + 1) d') {cn Wn Gn d0 : ℝ} (hc : ‖cOf ρ E₀‖ ≤ cn) (hW : ‖Wof ρ Y E₀‖ ≤ Wn) (hG : ‖Gof ρ (ω : ℂ) Y E₀‖ ≤ Gn)
    (hd0 : 0 ≤ d0) (hdn : ‖d'‖ ≤ d0 * ‖k₁‖) : ¬ (‖Aop ρ 0 e (ω : ℂ) (deltaG (ω : ℂ) Y E₀ k₁ d')‖ ≤
      (1 / (2 * (m : ℝ) + 1) + e) * (cn ^ 2 / ρ + d0 * (cn * Wn + ρ * Gn) / (2 * ((m : ℝ) + 2))) * ‖k₁‖) := by
  have hρ : 0 < ρ := Fact.out
  set Id : S ρ := (1 / 2 : ℂ) • integ ρ 0 d' with hId
  have hIdv : Van (m + 2) Id := (Van.integ hd).smul _
  have hAv := norm_Aop_van he hω (deltaG_van (ω := (ω : ℂ)) (Y := Y) (E₀ := E₀) hk hd)
  have hIdn : ‖Id‖ ≤ ρ * d0 / (2 * ((m : ℝ) + 2)) * ‖k₁‖ := by
    have h1 := norm_integ_van hd
    have h2 : ‖Id‖ = (1 / 2) * ‖integ ρ 0 d'‖ := by
      rw [hId, norm_smul]; simp
    rw [h2]
    have h3 : ρ / (((m + 1 : ℕ) : ℝ) + 1) * ‖d'‖ ≤ ρ / ((m : ℝ) + 2) * (d0 * ‖k₁‖) := by
      push_cast
      have : ((m : ℝ) + 1 + 1) = (m : ℝ) + 2 := by ring
      rw [this]
      exact mul_le_mul_of_nonneg_left hdn (by positivity)
    have h4 := h1.trans h3
    calc 1 / 2 * ‖integ ρ 0 d'‖ ≤ 1 / 2 * (ρ / ((m : ℝ) + 2) * (d0 * ‖k₁‖)) := by
          have : ‖integ ρ 0 d'‖ ≤ ρ / ((m : ℝ) + 2) * (d0 * ‖k₁‖) := by
            have := h1.trans h3; simpa using this
          linarith
      _ = ρ * d0 / (2 * ((m : ℝ) + 2)) * ‖k₁‖ := by field_simp
  have hBn : ‖Bop ρ 0 (ω : ℂ)‖ ≤ 1 / ρ := norm_Bop_real_le ρ 0 hω
  have hdelta : deltaG (ω : ℂ) Y E₀ k₁ d' = Id * Gof ρ (ω : ℂ) Y E₀ +
      cOf ρ E₀ * Bop ρ 0 (ω : ℂ) (Id * Wof ρ Y E₀ + cOf ρ E₀ * k₁) := by
    unfold deltaG Gof Wof
    rw [← hId]; ring_nf
  have hdG : ‖deltaG (ω : ℂ) Y E₀ k₁ d'‖ ≤
      (cn ^ 2 / ρ + d0 * (cn * Wn + ρ * Gn) / (2 * ((m : ℝ) + 2))) * ‖k₁‖ := by
    rw [hdelta]
    have hcn : 0 ≤ cn := (norm_nonneg _).trans hc
    have hWn : 0 ≤ Wn := (norm_nonneg _).trans hW
    have hGn : 0 ≤ Gn := (norm_nonneg _).trans hG
    have e1 : ‖Id * Gof ρ (ω : ℂ) Y E₀‖ ≤ ρ * d0 / (2 * ((m : ℝ) + 2)) * ‖k₁‖ * Gn :=
      (norm_mul_le _ _).trans (mul_le_mul hIdn hG (norm_nonneg _) (by positivity))
    have e2 : ‖Bop ρ 0 (ω : ℂ) (Id * Wof ρ Y E₀ + cOf ρ E₀ * k₁)‖ ≤
        1 / ρ * (ρ * d0 / (2 * ((m : ℝ) + 2)) * ‖k₁‖ * Wn + cn * ‖k₁‖) := by
      refine ((Bop ρ 0 (ω : ℂ)).le_opNorm _).trans (mul_le_mul hBn ?_ (norm_nonneg _) (by positivity))
      refine (norm_add_le _ _).trans (add_le_add ?_ ?_)
      · exact (norm_mul_le _ _).trans (mul_le_mul hIdn hW (norm_nonneg _) (by positivity))
      · exact (norm_mul_le _ _).trans (mul_le_mul_of_nonneg_right hc (norm_nonneg _))
    calc ‖Id * Gof ρ (ω : ℂ) Y E₀ + cOf ρ E₀ * Bop ρ 0 (ω : ℂ) (Id * Wof ρ Y E₀ + cOf ρ E₀ * k₁)‖
        ≤ ‖Id * Gof ρ (ω : ℂ) Y E₀‖ + ‖cOf ρ E₀ * Bop ρ 0 (ω : ℂ) (Id * Wof ρ Y E₀ + cOf ρ E₀ * k₁)‖ := norm_add_le _ _
      _ ≤ ρ * d0 / (2 * ((m : ℝ) + 2)) * ‖k₁‖ * Gn + cn * (1 / ρ * (ρ * d0 / (2 * ((m : ℝ) + 2)) * ‖k₁‖ * Wn + cn * ‖k₁‖)) :=
          add_le_add e1 ((norm_mul_le _ _).trans (mul_le_mul hc e2 (norm_nonneg _) hcn))
      _ = (cn ^ 2 / ρ + d0 * (cn * Wn + ρ * Gn) / (2 * ((m : ℝ) + 2))) * ‖k₁‖ := by field_simp; ring
  calc ‖Aop ρ 0 e (ω : ℂ) (deltaG (ω : ℂ) Y E₀ k₁ d')‖ ≤ (1 / (2 * (m : ℝ) + 1) + e) * ‖deltaG (ω : ℂ) Y E₀ k₁ d'‖ := hAv
    _ ≤ (1 / (2 * (m : ℝ) + 1) + e) * ((cn ^ 2 / ρ + d0 * (cn * Wn + ρ * Gn) / (2 * ((m : ℝ) + 2))) * ‖k₁‖) :=
        mul_le_mul_of_nonneg_left hdG (by positivity)
    _ = _ := by ring
end Core
section Column
open DSS.NKConcrete
theorem wrong_coe_dFodd (hp : ∀ e, ParityPres ρ e) {e : ℝ} {x : EOdd ρ} {L : S ρ × ℂ →L[ℂ] S ρ × ℂ}
    (hL : HasFDerivAt (Fmap ρ e) L (thetaX ρ (x : XP ρ))) (k : EOdd ρ) : ¬ (((dFodd hp e x k : EOdd ρ) : XP ρ) = (thetaX ρ).symm (L (thetaX ρ (k : XP ρ)))) := by
  have h1 := hasFDerivAt_Fx ρ hL
  obtain ⟨LV, hLV, hLVe⟩ := hasFDerivAt_subtype (V := Xodd ρ) (isClosed_Xodd ρ) x.2 h1 (hp e)
  have : dFodd hp e x = LV := hLV.fderiv
  rw [this, hLVe k]
  rfl
theorem wrong_dFgen_eq (e : ℝ) (x₀ : S ρ × ℂ) (Ê : S ρ) (dE : S ρ × ℂ →L[ℂ] S ρ) (h : S ρ × ℂ) (h2 : h.2 = 0) : ¬ (dFgen ρ e x₀ Ê dE h = (h.1 - Aop ρ 0 e x₀.2 (deltaG x₀.2 x₀.1 Ê h.1 (dE h)),
      Alg.coef ((0 : ℕ), (1 : ℤ)) h.1 + Alg.coef ((0 : ℕ), (-1 : ℤ)) h.1)) := by
  simp [dFgen, deltaG, h2]
theorem wrong_van_Aop {e : ℝ} {ω : ℂ} {n : ℕ} {f : S ρ} (hf : Van n f) : ¬ (Van n (Aop ρ 0 e ω f)) := by
  unfold Aop; exact Van.diagA _ hf
theorem wrong_high_column (hp : ∀ e, ParityPres ρ e) {P : Set ℝ} {e : ℝ} (he0 : 0 ≤ e) {x : EOdd ρ} {E₀ : S ρ} {ε : ℝ}
    {q : NNReal} (hF : FieldContrE P e (thetaX ρ (x : XP ρ)) E₀ ε q) {ω : ℝ} (hω : ω ≠ 0)
    (hxω : (thetaX ρ (x : XP ρ)).2 = (ω : ℂ)) (X : EOdd ρ →L[ℂ] EOdd ρ) {m : ℕ}
    (hX : ∀ v : EOdd ρ, Van m (thetaX ρ (v : XP ρ)).1 → (thetaX ρ (v : XP ρ)).2 = 0 → X v = v)
    (k : EOdd ρ) (hk : Van (m + 1) (thetaX ρ (k : XP ρ)).1) (hk2 : (thetaX ρ (k : XP ρ)).2 = 0)
    {cn Wn Gn d0 : ℝ} (hc : ‖cOf ρ E₀‖ ≤ cn) (hW : ‖Wof ρ (thetaX ρ (x : XP ρ)).1 E₀‖ ≤ Wn)
    (hG : ‖Gof ρ (thetaX ρ (x : XP ρ)).2 (thetaX ρ (x : XP ρ)).1 E₀‖ ≤ Gn) (hd0 : 0 ≤ d0)
    (hdn : ∀ dE : S ρ × ℂ →L[ℂ] S ρ, HasFDerivAt (fun y : S ρ × ℂ => Efix ρ e y.2 y.1) dE (thetaX ρ (x : XP ρ)) →
      (∀ k, dE k - fderiv ℂ (PhiJ ρ e) (E₀, thetaX ρ (x : XP ρ)) (dE k, 0) =
        fderiv ℂ (PhiJ ρ e) (E₀, thetaX ρ (x : XP ρ)) (0, k)) →
      ‖dE (thetaX ρ (k : XP ρ))‖ ≤ d0 * ‖(thetaX ρ (k : XP ρ)).1‖) : ¬ (‖(ContinuousLinearMap.id ℂ (EOdd ρ) - X ∘L dFodd hp e x) k‖ ≤
      (1 / (2 * (m : ℝ) + 1) + e) * (cn ^ 2 / ρ + d0 * (cn * Wn + ρ * Gn) / (2 * ((m : ℝ) + 2))) *
        ‖(thetaX ρ (k : XP ρ)).1‖) := by
  set θx := thetaX ρ (x : XP ρ) with hθx
  set kθ := thetaX ρ (k : XP ρ) with hkθ
  obtain ⟨L, dE, hL, hdE, hLeq, hLf⟩ := hasFDerivAt_Fmap hF.toFieldContr
  have hdEv : Van (m + 1) (dE kθ) := dE_van hF.toFieldContr hLeq hk hk2
  have hLk : L kθ = (kθ.1 - Aop ρ 0 e θx.2 (deltaG θx.2 θx.1 E₀ kθ.1 (dE kθ)),
      Alg.coef ((0 : ℕ), (1 : ℤ)) kθ.1 + Alg.coef ((0 : ℕ), (-1 : ℤ)) kθ.1) := by
    rw [hLf, dFgen_eq e θx E₀ dE kθ hk2]
  have hc0 : Alg.coef ((0 : ℕ), (1 : ℤ)) kθ.1 + Alg.coef ((0 : ℕ), (-1 : ℤ)) kθ.1 = 0 := by
    rw [hk 0 (by omega) 1, hk 0 (by omega) (-1)]; simp
  -- the vector t = k − dF k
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
  have hdG : Van m (deltaG θx.2 θx.1 E₀ kθ.1 (dE kθ)) := deltaG_van hk hdEv
  have hXt : X t = t := hX t (by rw [hθt]; exact van_Aop hdG) (by rw [hθt])
  have hXk : X k = k := hX k (hk.mono (Nat.le_succ m)) hk2
  have hcol : (ContinuousLinearMap.id ℂ (EOdd ρ) - X ∘L dFodd hp e x) k = t := by
    have : r = k - t := by rw [ht]; abel
    have h0 : (ContinuousLinearMap.id ℂ (EOdd ρ) - X ∘L dFodd hp e x) k = k - X (dFodd hp e x k) := rfl
    rw [h0, ← hr, this, map_sub, hXk, hXt]; abel
  rw [hcol]
  have hnorm : ‖t‖ = ‖Aop ρ 0 e θx.2 (deltaG θx.2 θx.1 E₀ kθ.1 (dE kθ))‖ := by
    have : ‖t‖ = ‖(t : XP ρ)‖ := rfl
    rw [this, norm_XP, hθt]; simp
  rw [hnorm]
  have hθx2 : θx.2 = (ω : ℂ) := hxω
  have hE₀ : Efix ρ e θx.2 θx.1 = E₀ := Efix_at hF.toFieldContr
  have hWn' : ‖Wof ρ θx.1 E₀‖ ≤ Wn := hW
  rw [hθx2]
  have hd' := hdn dE hdE hLeq
  have := high_core he0 hω (Y := θx.1) (E₀ := E₀) (k₁ := kθ.1) (d' := dE kθ) hk hdEv hc (by simpa using hWn')
    (by simpa [hθx2] using hG) hd0 hd'
  simpa [hθx2] using this
end Column
section DPhi
theorem wrong_hasDerivAt_Phi_Y (e : ℝ) (ω : ℂ) (Y k₁ E : S ρ) : ¬ (HasDerivAt (fun t : ℂ => Phi ρ e ω (Y + t • k₁) E) (dPhiY e ω Y k₁ E) 0) := by
  have hZ : ∀ t : ℂ, Zof ρ ω (Y + t • k₁) E = Zof ρ ω Y E + t • Bop ρ 0 ω (cOf ρ E * k₁) := by
    intro t; unfold Zof Wof; rw [mul_add, map_add, mul_smul_comm, map_smul]
  have hY : HasDerivAt (fun t : ℂ => Y + t • k₁) k₁ 0 := by
    simpa using HasDerivAt.const_add Y (HasDerivAt.smul_const (hasDerivAt_id (0 : ℂ)) k₁)
  have hZd : HasDerivAt (fun t : ℂ => Zof ρ ω Y E + t • Bop ρ 0 ω (cOf ρ E * k₁)) (Bop ρ 0 ω (cOf ρ E * k₁)) 0 := by
    simpa using HasDerivAt.const_add (Zof ρ ω Y E) (HasDerivAt.smul_const (hasDerivAt_id (0 : ℂ)) (Bop ρ 0 ω (cOf ρ E * k₁)))
  have hYY := hY.mul hY
  have hZZ := hZd.mul hZd
  have hP : HasDerivAt (fun t : ℂ => Pof ρ e ω (Y + t • k₁) E)
      (Y * k₁ + (e : ℂ) • (uEl ρ * (Zof ρ ω Y E * Bop ρ 0 ω (cOf ρ E * k₁)))) 0 := by
    have h1 := ((hYY.add ((hZZ.const_mul (uEl ρ)).const_smul (e : ℂ))).const_smul (1 / 2 : ℂ))
    have h2 : (algebraMap ℂ (S ρ) (1 / 2 : ℂ)) * 2 = 1 := by
      rw [← map_ofNat (algebraMap ℂ (S ρ)), ← map_mul]; norm_num
    have h3 := h1.congr_deriv (g' := Y * k₁ + (e : ℂ) • (uEl ρ * (Zof ρ ω Y E * Bop ρ 0 ω (cOf ρ E * k₁)))) (by
      simp only [zero_smul, add_zero]
      simp only [Algebra.smul_def]
      linear_combination (Y * k₁ + algebraMap ℂ (S ρ) (e : ℂ) * (uEl ρ * (Zof ρ ω Y E * Bop ρ 0 ω (cOf ρ E * k₁)))) * h2)
    refine h3.congr_of_eventuallyEq (Filter.Eventually.of_forall fun t => ?_)
    simp only [Pof, hZ, Pi.smul_apply, Pi.add_apply, Pi.mul_apply]
  have hQ : HasDerivAt (fun t : ℂ => Pof ρ e ω (Y + t • k₁) E + (e1 e : ℂ) • (uEl ρ * (E * (Pof ρ e ω (Y + t • k₁) E - E))))
      ((1 + (e1 e : ℂ) • (uEl ρ * E)) * (Y * k₁ + (e : ℂ) • (uEl ρ * (Zof ρ ω Y E * Bop ρ 0 ω (cOf ρ E * k₁))))) 0 := by
    have h1 := hP.add (((hP.sub_const E).const_mul E |>.const_mul (uEl ρ)).const_smul (e1 e : ℂ))
    refine h1.congr_deriv ?_
    simp only [Algebra.smul_def]; ring
  have hH := (Hop ρ 0 e).hasFDerivAt.comp_hasDerivAt (0 : ℂ) hQ
  exact hH
theorem wrong_norm_dEPhi_le {e : ℝ} {x₀ : S ρ × ℂ} {E₀ : S ρ} {ε : ℝ} {q : NNReal} (h : FieldContr e x₀ E₀ ε q) : ¬ (‖(fderiv ℂ (PhiJ ρ e) (E₀, x₀)).comp (ContinuousLinearMap.inl ℂ (S ρ) (S ρ × ℂ))‖ ≤ q) := by
  have hdiff := differentiableAt_PhiJ (ρ := ρ) e (E₀, x₀) h.re
  have hAE : HasFDerivAt (fun E => PhiJ ρ e (E, x₀))
      ((fderiv ℂ (PhiJ ρ e) (E₀, x₀)).comp (ContinuousLinearMap.inl ℂ (S ρ) (S ρ × ℂ))) E₀ :=
    HasFDerivAt.comp (g := PhiJ ρ e) E₀ hdiff.hasFDerivAt ((hasFDerivAt_id E₀).prodMk (hasFDerivAt_const x₀ E₀))
  exact hAE.le_of_lipschitzOn (Metric.closedBall_mem_nhds E₀ h.ε_pos) h.contr.self_of_nhds.2
theorem wrong_D_zero_k {e : ℝ} {x₀ : S ρ × ℂ} {E₀ : S ρ} {ε : ℝ} {q : NNReal} (h : FieldContr e x₀ E₀ ε q) {k : S ρ × ℂ}
    (hk2 : k.2 = 0) : ¬ (fderiv ℂ (PhiJ ρ e) (E₀, x₀) (0, k) = dPhiY e x₀.2 x₀.1 k.1 E₀) := by
  have hdiff := differentiableAt_PhiJ (ρ := ρ) e (E₀, x₀) h.re
  have hd : HasDerivAt (fun t : ℂ => PhiJ ρ e (E₀, x₀ + t • k)) (fderiv ℂ (PhiJ ρ e) (E₀, x₀) (0, k)) 0 := by
    have h1 : HasDerivAt (fun t : ℂ => ((E₀, x₀ + t • k) : S ρ × (S ρ × ℂ))) (0, k) 0 := by
      refine HasDerivAt.prodMk (hasDerivAt_const _ _) ?_
      simpa using HasDerivAt.const_add x₀ (HasDerivAt.smul_const (hasDerivAt_id (0 : ℂ)) k)
    have h2 : HasFDerivAt (PhiJ ρ e) (fderiv ℂ (PhiJ ρ e) (E₀, x₀))
        ((fun t : ℂ => ((E₀, x₀ + t • k) : S ρ × (S ρ × ℂ))) 0) := by simpa using hdiff.hasFDerivAt
    exact h2.comp_hasDerivAt (0 : ℂ) h1
  have he : (fun t : ℂ => PhiJ ρ e (E₀, x₀ + t • k)) = fun t : ℂ => Phi ρ e x₀.2 (x₀.1 + t • k.1) E₀ := by
    funext t; simp [PhiJ, hk2]
  rw [he] at hd
  exact hd.unique (hasDerivAt_Phi_Y e x₀.2 x₀.1 k.1 E₀)
theorem wrong_dE_norm {e : ℝ} {x₀ : S ρ × ℂ} {E₀ : S ρ} {ε : ℝ} {q : NNReal} (h : FieldContr e x₀ E₀ ε q)
    {ω : ℝ} (hω : ω ≠ 0) (hxω : x₀.2 = (ω : ℂ)) {dE : S ρ × ℂ →L[ℂ] S ρ}
    (hLeq : ∀ k, dE k - fderiv ℂ (PhiJ ρ e) (E₀, x₀) (dE k, 0) = fderiv ℂ (PhiJ ρ e) (E₀, x₀) (0, k)) {k : S ρ × ℂ}
    (hk2 : k.2 = 0) {y1 z1 cn : ℝ} (hy : ‖(1 + (e1 e : ℂ) • (uEl ρ * E₀)) * x₀.1‖ ≤ y1)
    (hz : ‖(1 + (e1 e : ℂ) • (uEl ρ * E₀)) * ((e : ℂ) • (uEl ρ * Zof ρ x₀.2 x₀.1 E₀))‖ ≤ z1)
    (hc : ‖cOf ρ E₀‖ ≤ cn) : ¬ (‖dE k‖ ≤ (y1 + z1 * cn / ρ) / (1 - q) * ‖k.1‖) := by
  have hρ : 0 < ρ := Fact.out
  have hq1 : 0 < 1 - (q : ℝ) := by linarith [h.q_lt]
  set D := fderiv ℂ (PhiJ ρ e) (E₀, x₀) with hD
  have hAq := norm_dEPhi_le h
  have hb : ‖D (0, k)‖ ≤ (y1 + z1 * cn / ρ) * ‖k.1‖ := by
    rw [hD, D_zero_k h hk2]
    unfold dPhiY
    have hB : ‖Bop ρ 0 (ω : ℂ)‖ ≤ 1 / ρ := norm_Bop_real_le ρ 0 hω
    have hsplit : (1 + (e1 e : ℂ) • (uEl ρ * E₀)) * (x₀.1 * k.1 + (e : ℂ) • (uEl ρ * (Zof ρ x₀.2 x₀.1 E₀ * Bop ρ 0 x₀.2 (cOf ρ E₀ * k.1)))) =
        ((1 + (e1 e : ℂ) • (uEl ρ * E₀)) * x₀.1) * k.1 +
          ((1 + (e1 e : ℂ) • (uEl ρ * E₀)) * ((e : ℂ) • (uEl ρ * Zof ρ x₀.2 x₀.1 E₀))) * Bop ρ 0 x₀.2 (cOf ρ E₀ * k.1) := by
      simp only [Algebra.smul_def]; ring
    rw [hsplit]
    have hB' : ‖Bop ρ 0 x₀.2‖ ≤ 1 / ρ := by rw [hxω]; exact hB
    have hck : ‖cOf ρ E₀ * k.1‖ ≤ cn * ‖k.1‖ := (norm_mul_le _ _).trans (mul_le_mul_of_nonneg_right hc (norm_nonneg _))
    have hv : ‖(1 + (e1 e : ℂ) • (uEl ρ * E₀)) * x₀.1 * k.1 +
        (1 + (e1 e : ℂ) • (uEl ρ * E₀)) * ((e : ℂ) • (uEl ρ * Zof ρ x₀.2 x₀.1 E₀)) * Bop ρ 0 x₀.2 (cOf ρ E₀ * k.1)‖ ≤
        (y1 + z1 * cn / ρ) * ‖k.1‖ := by
      refine (norm_add_le _ _).trans ?_
      have t1 : ‖(1 + (e1 e : ℂ) • (uEl ρ * E₀)) * x₀.1 * k.1‖ ≤ y1 * ‖k.1‖ :=
        (norm_mul_le _ _).trans (mul_le_mul_of_nonneg_right hy (norm_nonneg _))
      have t2 : ‖(1 + (e1 e : ℂ) • (uEl ρ * E₀)) * ((e : ℂ) • (uEl ρ * Zof ρ x₀.2 x₀.1 E₀)) * Bop ρ 0 x₀.2 (cOf ρ E₀ * k.1)‖ ≤
          z1 * cn / ρ * ‖k.1‖ := by
        refine (norm_mul_le _ _).trans ?_
        have hz0 : 0 ≤ z1 := (norm_nonneg _).trans hz
        calc ‖(1 + (e1 e : ℂ) • (uEl ρ * E₀)) * ((e : ℂ) • (uEl ρ * Zof ρ x₀.2 x₀.1 E₀))‖ *
            ‖Bop ρ 0 x₀.2 (cOf ρ E₀ * k.1)‖ ≤ z1 * (1 / ρ * (cn * ‖k.1‖)) :=
              mul_le_mul hz (((Bop ρ 0 x₀.2).le_opNorm _).trans (mul_le_mul hB' hck (norm_nonneg _) (by positivity)))
                (norm_nonneg _) hz0
          _ = z1 * cn / ρ * ‖k.1‖ := by ring
      calc _ ≤ y1 * ‖k.1‖ + z1 * cn / ρ * ‖k.1‖ := add_le_add t1 t2
        _ = (y1 + z1 * cn / ρ) * ‖k.1‖ := by ring
    exact ((ContinuousLinearMap.le_opNorm _ _).trans (mul_le_of_le_one_left (norm_nonneg _) (norm_Hop_le ρ 0 e))).trans hv
  have h1 : dE k = fderiv ℂ (PhiJ ρ e) (E₀, x₀) (dE k, 0) + D (0, k) := by
    rw [← hLeq k]; abel
  have h2 : ‖fderiv ℂ (PhiJ ρ e) (E₀, x₀) (dE k, 0)‖ ≤ q * ‖dE k‖ := by
    have := ((fderiv ℂ (PhiJ ρ e) (E₀, x₀)).comp (ContinuousLinearMap.inl ℂ (S ρ) (S ρ × ℂ))).le_opNorm (dE k)
    simp only [ContinuousLinearMap.comp_apply, ContinuousLinearMap.inl_apply] at this
    exact this.trans (mul_le_mul_of_nonneg_right hAq (norm_nonneg _))
  have h3 : ‖dE k‖ ≤ q * ‖dE k‖ + (y1 + z1 * cn / ρ) * ‖k.1‖ := by
    calc ‖dE k‖ = ‖fderiv ℂ (PhiJ ρ e) (E₀, x₀) (dE k, 0) + D (0, k)‖ := by rw [← h1]
      _ ≤ _ := (norm_add_le _ _).trans (add_le_add h2 hb)
  rw [div_mul_eq_mul_div, le_div_iff₀ hq1]
  nlinarith
end DPhi
section Final
open DSS.NKConcrete
theorem wrong_high_column_nums (hp : ∀ e, ParityPres ρ e) {P : Set ℝ} {e : ℝ} (he0 : 0 ≤ e) {x : EOdd ρ} {E₀ : S ρ} {ε : ℝ}
    {q : NNReal} (hF : FieldContrE P e (thetaX ρ (x : XP ρ)) E₀ ε q) {ω : ℝ} (hω : ω ≠ 0)
    (hxω : (thetaX ρ (x : XP ρ)).2 = (ω : ℂ)) (X : EOdd ρ →L[ℂ] EOdd ρ) {m : ℕ}
    (hX : ∀ v : EOdd ρ, Van m (thetaX ρ (v : XP ρ)).1 → (thetaX ρ (v : XP ρ)).2 = 0 → X v = v)
    (k : EOdd ρ) (hk : Van (m + 1) (thetaX ρ (k : XP ρ)).1) (hk2 : (thetaX ρ (k : XP ρ)).2 = 0)
    {cn Wn Gn y1 z1 : ℝ} (hc : ‖cOf ρ E₀‖ ≤ cn) (hW : ‖Wof ρ (thetaX ρ (x : XP ρ)).1 E₀‖ ≤ Wn)
    (hG : ‖Gof ρ (thetaX ρ (x : XP ρ)).2 (thetaX ρ (x : XP ρ)).1 E₀‖ ≤ Gn)
    (hy : ‖(1 + (e1 e : ℂ) • (uEl ρ * E₀)) * (thetaX ρ (x : XP ρ)).1‖ ≤ y1)
    (hz : ‖(1 + (e1 e : ℂ) • (uEl ρ * E₀)) * ((e : ℂ) • (uEl ρ * Zof ρ (thetaX ρ (x : XP ρ)).2 (thetaX ρ (x : XP ρ)).1 E₀))‖ ≤ z1) : ¬ (‖(ContinuousLinearMap.id ℂ (EOdd ρ) - X ∘L dFodd hp e x) k‖ ≤
      (1 / (2 * (m : ℝ) + 1) + e) * (cn ^ 2 / ρ + ((y1 + z1 * cn / ρ) / (1 - q)) * (cn * Wn + ρ * Gn) / (2 * ((m : ℝ) + 2))) *
        ‖(thetaX ρ (k : XP ρ)).1‖) := by
  have hρ : 0 < ρ := Fact.out
  have hq1 : 0 < 1 - (q : ℝ) := by linarith [hF.toFieldContr.q_lt]
  have hy0 : 0 ≤ y1 := (norm_nonneg _).trans hy
  have hz0 : 0 ≤ z1 := (norm_nonneg _).trans hz
  have hcn : 0 ≤ cn := (norm_nonneg _).trans hc
  refine high_column hp he0 hF hω hxω X hX k hk hk2 hc hW hG (d0 := (y1 + z1 * cn / ρ) / (1 - q)) (by positivity)
    (fun dE hdE hLeq => dE_norm hF.toFieldContr hω hxω hLeq hk2 hy hz hc)
end Final
end DSS.NKHigh

-- NKLipT
set_option linter.unusedSectionVars false
namespace DSS.NKLipT
open Metric Set DSS.NKAlgebra DSS.NKComplexE DSS.NKComplexCol
variable {ρ : ℝ} [Fact (0 < ρ)]
theorem wrong_PofC_sub (e ω : ℂ) (Y E E' : S ρ) : ¬ (PofC ρ e ω Y E - PofC ρ e ω Y E' = (1 / 2 : ℂ) • (e • (uEl ρ * ((Zof ρ ω Y E + Zof ρ ω Y E') *
      (Zof ρ ω Y E - Zof ρ ω Y E'))))) := by
  unfold PofC
  rw [← smul_sub, add_sub_add_left_eq_sub, ← smul_sub, ← mul_sub]
  congr 3
  ring
theorem wrong_PhiT_inner_sub (e ω : ℂ) (Y E E' : S ρ) : ¬ ((PofC ρ e ω Y E + (e / (1 - e)) • (uEl ρ * (E * (PofC ρ e ω Y E - E)))) -
      (PofC ρ e ω Y E' + (e / (1 - e)) • (uEl ρ * (E' * (PofC ρ e ω Y E' - E')))) =
    (PofC ρ e ω Y E - PofC ρ e ω Y E') + (e / (1 - e)) • (uEl ρ * ((E - E') * (PofC ρ e ω Y E - E) +
      E' * ((PofC ρ e ω Y E - PofC ρ e ω Y E') - (E - E'))))) := by
  rw [add_sub_add_comm, ← smul_sub, ← mul_sub]
  congr 3
  ring
theorem wrong_lip_PhiT {N₀ : ℕ} {e ω : ℂ} {Y E₁ : S ρ} {ε₁ K Wb Zb Pb Eb gH ae a1 : ℝ} (hε : 0 ≤ ε₁)
    (hB : ‖Bop ρ 0 ω‖ ≤ K / ρ) (hW : ∀ E ∈ closedBall E₁ ε₁, ‖Wof ρ Y E‖ ≤ Wb)
    (hZ : ∀ E ∈ closedBall E₁ ε₁, ‖Zof ρ ω Y E‖ ≤ Zb) (hP : ∀ E ∈ closedBall E₁ ε₁, ‖PofC ρ e ω Y E‖ ≤ Pb)
    (hE : ∀ E ∈ closedBall E₁ ε₁, ‖E‖ ≤ Eb) (hae : ‖e‖ ≤ ae) (ha1 : ‖e / (1 - e)‖ ≤ a1) (hgH : ‖HopT ρ N₀ e‖ ≤ gH) : ¬ (∀ E ∈ closedBall E₁ ε₁, ∀ E' ∈ closedBall E₁ ε₁,
      ‖PhiT ρ N₀ e ω Y E - PhiT ρ N₀ e ω Y E'‖ ≤ qbT ρ gH ae a1 K Wb Zb Pb Eb ε₁ * ‖E - E'‖) := by
  have hρ := Fact.out (p := 0 < ρ)
  intro E hE₀ E' hE'₀
  have hc := mem_closedBall_self (x := E₁) hε
  have hWb : 0 ≤ Wb := (norm_nonneg _).trans (hW _ hc)
  have hZb : 0 ≤ Zb := (norm_nonneg _).trans (hZ _ hc)
  have hPb : 0 ≤ Pb := (norm_nonneg _).trans (hP _ hc)
  have hEb : 0 ≤ Eb := (norm_nonneg _).trans (hE _ hc)
  have hKr : 0 ≤ K / ρ := (norm_nonneg _).trans hB
  have hK : 0 ≤ K := by
    have := mul_nonneg hKr hρ.le
    rwa [div_mul_cancel₀ _ hρ.ne'] at this
  have hae0 : 0 ≤ ae := (norm_nonneg _).trans hae
  have ha10 : 0 ≤ a1 := (norm_nonneg _).trans ha1
  have hgH0 : 0 ≤ gH := (norm_nonneg _).trans hgH
  set d := ‖E - E'‖ with hd
  have hd0 : 0 ≤ d := norm_nonneg _
  have hd2 : d ≤ 2 * ε₁ := by
    rw [hd, ← dist_eq_norm]
    calc dist E E' ≤ dist E E₁ + dist E' E₁ := dist_triangle_right _ _ _
      _ ≤ ε₁ + ε₁ := add_le_add (mem_closedBall.1 hE₀) (mem_closedBall.1 hE'₀)
      _ = 2 * ε₁ := by ring
  set ν := Real.exp (ρ * ε₁) with hν
  have hν1 : 0 ≤ ν := (Real.exp_pos _).le
  have hΔW : ‖Wof ρ Y E - Wof ρ Y E'‖ ≤ Wb * (ρ / 2 * d * ν) := by
    refine (norm_Wof_sub_le Y E E' (le_refl d)).trans ?_
    refine mul_le_mul (hW _ hE'₀) ?_ (by positivity) hWb
    refine mul_le_mul_of_nonneg_left (Real.exp_le_exp.2 (by nlinarith)) (by positivity)
  have hΔZ : ‖Zof ρ ω Y E - Zof ρ ω Y E'‖ ≤ 1 / 2 * K * ν * Wb * d := by
    unfold Zof
    rw [← map_sub]
    calc ‖Bop ρ 0 ω (Wof ρ Y E - Wof ρ Y E')‖ ≤ ‖Bop ρ 0 ω‖ * ‖Wof ρ Y E - Wof ρ Y E'‖ := ContinuousLinearMap.le_opNorm _ _
      _ ≤ K / ρ * (Wb * (ρ / 2 * d * ν)) := mul_le_mul hB hΔW (norm_nonneg _) hKr
      _ = 1 / 2 * K * ν * Wb * d := by field_simp
  have hΔP : ‖PofC ρ e ω Y E - PofC ρ e ω Y E'‖ ≤ 1 / 2 * ae * ρ * K * ν * Zb * Wb * d := by
    rw [PofC_sub, norm_smul, norm_smul]
    simp only [norm_div, norm_one, Complex.norm_ofNat]
    have h1 : ‖Zof ρ ω Y E + Zof ρ ω Y E'‖ ≤ 2 * Zb :=
      (norm_add_le _ _).trans (by linarith [hZ _ hE₀, hZ _ hE'₀])
    have h2 : ‖uEl ρ * ((Zof ρ ω Y E + Zof ρ ω Y E') * (Zof ρ ω Y E - Zof ρ ω Y E'))‖ ≤
        ρ * (2 * Zb * (1 / 2 * K * ν * Wb * d)) :=
      (norm_uEl_mul_le _).trans (mul_le_mul_of_nonneg_left
        ((norm_mul_le _ _).trans (mul_le_mul h1 hΔZ (norm_nonneg _) (by positivity))) hρ.le)
    calc 1 / 2 * (‖e‖ * ‖uEl ρ * ((Zof ρ ω Y E + Zof ρ ω Y E') * (Zof ρ ω Y E - Zof ρ ω Y E'))‖)
        ≤ 1 / 2 * (ae * (ρ * (2 * Zb * (1 / 2 * K * ν * Wb * d)))) :=
          mul_le_mul_of_nonneg_left (mul_le_mul hae h2 (norm_nonneg _) hae0) (by norm_num)
      _ = 1 / 2 * ae * ρ * K * ν * Zb * Wb * d := by ring
  have hΨ : ‖(PofC ρ e ω Y E + (e / (1 - e)) • (uEl ρ * (E * (PofC ρ e ω Y E - E)))) -
      (PofC ρ e ω Y E' + (e / (1 - e)) • (uEl ρ * (E' * (PofC ρ e ω Y E' - E'))))‖ ≤
      ((1 + a1 * ρ * Eb) * (1 / 2 * ae * ρ * K * ν * Zb * Wb) + a1 * ρ * (Pb + 2 * Eb)) * d := by
    rw [PhiT_inner_sub]
    set ΔP := PofC ρ e ω Y E - PofC ρ e ω Y E' with hΔPdef
    have h3 : ‖(E - E') * (PofC ρ e ω Y E - E) + E' * (ΔP - (E - E'))‖ ≤ d * (Pb + Eb) + Eb * (‖ΔP‖ + d) := by
      refine (norm_add_le _ _).trans (add_le_add ?_ ?_)
      · refine (norm_mul_le _ _).trans (mul_le_mul_of_nonneg_left ((norm_sub_le _ _).trans
          (add_le_add (hP _ hE₀) (hE _ hE₀))) hd0)
      · refine (norm_mul_le _ _).trans (mul_le_mul (hE _ hE'₀) ((norm_sub_le _ _).trans (le_refl _)) (norm_nonneg _) hEb)
    refine (norm_add_le _ _).trans ?_
    rw [norm_smul]
    have h4 : ‖uEl ρ * ((E - E') * (PofC ρ e ω Y E - E) + E' * (ΔP - (E - E')))‖ ≤
        ρ * (d * (Pb + Eb) + Eb * (‖ΔP‖ + d)) := (norm_uEl_mul_le _).trans (mul_le_mul_of_nonneg_left h3 hρ.le)
    have h5 : ‖e / (1 - e)‖ * ‖uEl ρ * ((E - E') * (PofC ρ e ω Y E - E) + E' * (ΔP - (E - E')))‖ ≤
        a1 * (ρ * (d * (Pb + Eb) + Eb * (‖ΔP‖ + d))) := mul_le_mul ha1 h4 (norm_nonneg _) ha10
    have h6 : ‖ΔP‖ ≤ 1 / 2 * ae * ρ * K * ν * Zb * Wb * d := hΔP
    nlinarith [mul_nonneg ha10 hρ.le, mul_nonneg (mul_nonneg ha10 hρ.le) hEb, mul_nonneg hEb hd0,
      mul_nonneg (mul_nonneg ha10 hρ.le) (mul_nonneg hEb (norm_nonneg ΔP))]
  unfold PhiT
  rw [← map_sub]
  unfold qbT
  calc ‖HopT ρ N₀ e (_ - _)‖ ≤ ‖HopT ρ N₀ e‖ * ‖(_ : S ρ) - _‖ := ContinuousLinearMap.le_opNorm _ _
    _ ≤ gH * (((1 + a1 * ρ * Eb) * (1 / 2 * ae * ρ * K * ν * Zb * Wb) + a1 * ρ * (Pb + 2 * Eb)) * d) :=
      mul_le_mul hgH hΨ (norm_nonneg _) hgH0
    _ = _ := by rw [hν]; ring
theorem wrong_cnums_of_numbers {N₀ : ℕ} {U : Set ℂ} {x₀ : ℂ → S ρ × ℂ} {E₁ : S ρ} {ε₁ q R' K Wb Zb Pb Eb gH ae a1 s : ℝ}
    {ωc : ℝ} (hU : IsOpen U) (hx : DifferentiableOn ℂ x₀ U) (hgood : ∀ e ∈ U, Good N₀ e (x₀ e).2) (hε : 0 < ε₁)
    (hq0 : 0 ≤ q) (hq1 : q < 1) (hR : 0 < R') (hωc : ωc ≠ 0) (hs : s < 1) (hK : 1 / (1 - s) ≤ K)
    (hω : ∀ e ∈ U, ‖(x₀ e).2 - (ωc : ℂ)‖ + R' ≤ s * |ωc|)
    (hqb : qbT ρ gH ae a1 K Wb Zb Pb Eb ε₁ ≤ q) (hae : ∀ e ∈ U, ‖e‖ ≤ ae) (ha1 : ∀ e ∈ U, ‖e / (1 - e)‖ ≤ a1)
    (hgH : ∀ e ∈ U, ‖HopT ρ N₀ e‖ ≤ gH)
    (hbd : ∀ e ∈ U, ∀ y : S ρ × ℂ, dist y (x₀ e) < R' →
      (∀ E ∈ closedBall E₁ ε₁, ‖Wof ρ y.1 E‖ ≤ Wb) ∧ (∀ E ∈ closedBall E₁ ε₁, ‖Zof ρ y.2 y.1 E‖ ≤ Zb) ∧
        (∀ E ∈ closedBall E₁ ε₁, ‖PofC ρ e y.2 y.1 E‖ ≤ Pb) ∧ (∀ E ∈ closedBall E₁ ε₁, ‖E‖ ≤ Eb))
    (hres : ∀ e ∈ U, ∀ y : S ρ × ℂ, dist y (x₀ e) < R' → ‖PhiT ρ N₀ e y.2 y.1 E₁ - E₁‖ < (1 - q) * ε₁) : ¬ (CNums N₀ U x₀ E₁ ε₁ q R') := by
  have hρ : 0 < ρ := Fact.out
  refine ⟨hU, hx, hgood, hε, hq0, hq1, hR, fun e he y hy => ?_, hres⟩
  have hB : ‖Bop ρ 0 y.2‖ ≤ K / ρ := by
    have h1 : ‖y.2 - (ωc : ℂ)‖ ≤ s * |ωc| := by
      have : ‖y.2 - (x₀ e).2‖ < R' := by
        have h := hy
        rw [dist_eq_norm, Prod.norm_def, max_lt_iff] at h
        simpa using h.2
      calc ‖y.2 - (ωc : ℂ)‖ ≤ ‖y.2 - (x₀ e).2‖ + ‖(x₀ e).2 - (ωc : ℂ)‖ := norm_sub_le_norm_sub_add_norm_sub _ _ _
        _ ≤ s * |ωc| := by linarith [hω e he]
    have := norm_Bop_near (ρ := ρ) hωc hs h1
    refine this.trans ?_
    calc 1 / ρ * (1 / (1 - s)) ≤ 1 / ρ * K := mul_le_mul_of_nonneg_left hK (by positivity)
      _ = K / ρ := by ring
  obtain ⟨hW, hZ, hP, hE⟩ := hbd e he y hy
  refine LipschitzOnWith.of_dist_le_mul fun E hE₀ E' hE'₀ => ?_
  rw [Real.coe_toNNReal q hq0, dist_eq_norm, dist_eq_norm]
  exact (lip_PhiT hε.le hB hW hZ hP hE (hae e he) (ha1 e he) (hgH e he) E hE₀ E' hE'₀).trans
    (mul_le_mul_of_nonneg_right hqb (norm_nonneg _))
theorem wrong_good_of_numbers {N₀ : ℕ} {U : Set ℂ} {x₀ : ℂ → S ρ × ℂ} {ωc s R' : ℝ} (hs : s < 1) (hR : 0 < R')
    (hω : ∀ e ∈ U, ‖(x₀ e).2 - (ωc : ℂ)‖ + R' ≤ s * |ωc|)
    (hlow : ∀ e ∈ U, ‖e‖ < 1 ∧ -(1 / (2 * (N₀ : ℝ) + 1)) < e.re) : ¬ (∀ e ∈ U, Good N₀ e (x₀ e).2) := by
  intro e he
  have h1 := hω e he
  have hωc : 0 < |ωc| := by
    by_contra hc
    have : |ωc| = 0 := le_antisymm (not_lt.1 hc) (abs_nonneg _)
    nlinarith [norm_nonneg ((x₀ e).2 - (ωc : ℂ))]
  have hre : ((x₀ e).2).re ≠ 0 := by
    intro h0
    have h2 : |ωc| ≤ ‖(x₀ e).2 - (ωc : ℂ)‖ := by
      have := Complex.abs_re_le_norm ((x₀ e).2 - (ωc : ℂ))
      simpa [h0, abs_sub_comm] using this
    nlinarith
  exact good_of_re hre (hlow e he).1 (hlow e he).2
end DSS.NKLipT

