import DSS.NKFinalSmooth
import DSS.NKBoxLocal
import DSS.NKConcrete
import Mathlib.Analysis.Calculus.Deriv.Prod

/-!
# The far columns at high powers (proof/A_all.md §3, "High powers: `j ≥ J+2`, every `μ`"; nk_point.py:348; row 78; #1329)

The first part: the orders. `Van n f` says `f_{jμ} = 0` for `j < n` (`NKVolterra`). Here `Φ(E; Y)` depends on `Y` only through
its order (`Van.Phi_subY`: `Y − Y′` of order `n` gives `Φ(E; Y) − Φ(E; Y′)` of order `n`, with `E` the same).
-/

set_option linter.unusedSectionVars false

namespace DSS.NKHigh

open DSS.NKAlgebra

variable {ρ : ℝ} [Fact (0 < ρ)]

/-- **`Φ` changes by an order-`n` term when `Y` does** (`E` fixed). -/
theorem Van.Phi_subY (e : ℝ) (ω : ℂ) (E : S ρ) {n : ℕ} {Y Y' : S ρ} (h : Van n (Y - Y')) :
    Van n (Phi ρ e ω Y E - Phi ρ e ω Y' E) := by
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

section Deriv

open Filter Topology Metric

/-- `Van n` as a closed subspace. -/
def vanSub (ρ : ℝ) [Fact (0 < ρ)] (n : ℕ) : Submodule ℂ (S ρ) where
  carrier := {f | Van n f}
  add_mem' := fun {_ _} ha hb => ha.add hb
  zero_mem' := fun j _ μ => by simp
  smul_mem' := fun c _ hx => hx.smul c

/-- A derivative along `v` lies in a closed subspace `V` if every difference `g(x + t v) − g(x)` does. -/
theorem deriv_mem_of_diff {X F : Type*} [NormedAddCommGroup X] [NormedSpace ℂ X] [NormedAddCommGroup F] [NormedSpace ℂ F]
    {V : Submodule ℂ F} (hV : IsClosed (V : Set F)) {g : X → F} {D : X →L[ℂ] F} {x v : X} (hg : HasFDerivAt g D x)
    (hmem : ∀ t : ℂ, g (x + t • v) - g x ∈ V) : D v ∈ V := by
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

/-- **Neumann series in a closed subspace**: `v = A v + b`, `‖A‖ ≤ q < 1`, `A` and `b` in the subspace give `v` in it. -/
theorem neumann_mem {F : Type*} [NormedAddCommGroup F] [NormedSpace ℂ F] [CompleteSpace F] {V : Submodule ℂ F}
    (hV : IsClosed (V : Set F)) {A : F →L[ℂ] F} {q : ℝ} (hAq : ‖A‖ ≤ q) (hq0 : 0 ≤ q) (hq : q < 1)
    (hA : ∀ v ∈ V, A v ∈ V) {b v : F} (hb : b ∈ V) (hv : v = A v + b) : v ∈ V := by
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

/-- **The derivative of the field keeps the order**: if `k = (k₁, 0)` with `k₁` of order `n`, so is `dE k`
(`dE k = A dE k + b`, both `A` and `b` keep the order, `‖A‖ ≤ q < 1`). -/
theorem dE_van {e : ℝ} {x₀ : S ρ × ℂ} {E₀ : S ρ} {ε : ℝ} {q : NNReal} (h : FieldContr e x₀ E₀ ε q)
    {L : S ρ × ℂ →L[ℂ] S ρ}
    (hLeq : ∀ k, L k - fderiv ℂ (PhiJ ρ e) (E₀, x₀) (L k, 0) = fderiv ℂ (PhiJ ρ e) (E₀, x₀) (0, k)) {n : ℕ}
    {k : S ρ × ℂ} (hk : Van n k.1) (hk2 : k.2 = 0) : Van n (L k) := by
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

theorem norm_le_of_coef_le {f g : S ρ} {C : ℝ} (h : ∀ p, ‖Alg.coef p g‖ ≤ C * ‖Alg.coef p f‖) : ‖g‖ ≤ C * ‖f‖ := by
  rw [Alg.norm_eq_tsum g, Alg.norm_eq_tsum f, ← tsum_mul_left]
  refine Summable.tsum_le_tsum (fun p => ?_) (Alg.summable_coef g) ((Alg.summable_coef f).mul_left C)
  calc ‖Alg.coef p g‖ * wt ρ 0 p ≤ (C * ‖Alg.coef p f‖) * wt ρ 0 p :=
        mul_le_mul_of_nonneg_right (h p) (Weight.pos (w := wt ρ 0) p).le
    _ = C * (‖Alg.coef p f‖ * wt ρ 0 p) := by ring

/-- **`A_e` at high powers**: if `f` has order `n`, then `‖A_e(ω) f‖ ≤ (1/(2n+1) + e)‖f‖` for real `ω ≠ 0`, `e ≥ 0`. -/
theorem norm_Aop_van {e : ℝ} (he : 0 ≤ e) {ω : ℝ} (hω : ω ≠ 0) {n : ℕ} {f : S ρ} (hf : Van n f) :
    ‖Aop ρ 0 e (ω : ℂ) f‖ ≤ (1 / (2 * (n : ℝ) + 1) + e) * ‖f‖ := by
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

/-- **`∫` at high powers**: if `f` has order `n`, then `‖∫ f‖ ≤ ρ/(n+1) ‖f‖` (`∫` divides the power `j ≥ n` by `j + 1`). -/
theorem norm_integ_van {n : ℕ} {f : S ρ} (hf : Van n f) : ‖integ ρ 0 f‖ ≤ ρ / ((n : ℝ) + 1) * ‖f‖ := by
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

/-- The change of `G = cZ` for a change `d'` of the field `E` and a direction `k₁` of `Y` (`h₂ = 0`): `δc = c · ½∫d′`,
`δW = δc Y + c k₁`, `δZ = B(ω) δW`, `δG = δc Z + c δZ` (the note's derivative, `dFgen` with `h₂ = 0`). -/
noncomputable def deltaG (ω : ℂ) (Y E₀ k₁ d' : S ρ) : S ρ :=
  cOf ρ E₀ * ((1 / 2 : ℂ) • integ ρ 0 d') * Zof ρ ω Y E₀ +
    cOf ρ E₀ * Bop ρ 0 ω (cOf ρ E₀ * ((1 / 2 : ℂ) • integ ρ 0 d') * Y + cOf ρ E₀ * k₁)

theorem deltaG_van {ω : ℂ} {m : ℕ} {Y E₀ k₁ d' : S ρ} (hk : Van (m + 1) k₁) (hd : Van (m + 1) d') :
    Van m (deltaG ω Y E₀ k₁ d') := by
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

/-- **`‖A δG‖` at high powers**, from the norms of the fields: with `‖c‖ ≤ cn`, `‖cY‖ ≤ Wn`, `‖cZ‖ ≤ Gn` and `‖d′‖ ≤ d0 ‖k₁‖`
for `d′` and `k₁` of order `m + 1`: `‖A_e(ω) δG‖ ≤ (1/(2m+1) + e) (cn²/ρ + d0 (cn Wn + ρ Gn)/(2(m+2))) ‖k₁‖`. For
`m + 1 = J + 2` this is the note's `high` (nk_point.py:348) without the rounding term. -/
theorem high_core {e : ℝ} (he : 0 ≤ e) {ω : ℝ} (hω : ω ≠ 0) {m : ℕ} {Y E₀ k₁ d' : S ρ} (hk : Van (m + 1) k₁)
    (hd : Van (m + 1) d') {cn Wn Gn d0 : ℝ} (hc : ‖cOf ρ E₀‖ ≤ cn) (hW : ‖Wof ρ Y E₀‖ ≤ Wn) (hG : ‖Gof ρ (ω : ℂ) Y E₀‖ ≤ Gn)
    (hd0 : 0 ≤ d0) (hdn : ‖d'‖ ≤ d0 * ‖k₁‖) :
    ‖Aop ρ 0 e (ω : ℂ) (deltaG (ω : ℂ) Y E₀ k₁ d')‖ ≤
      (1 / (2 * (m : ℝ) + 1) + e) * (cn ^ 2 / ρ + d0 * (cn * Wn + ρ * Gn) / (2 * ((m : ℝ) + 2))) * ‖k₁‖ := by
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

/-- **`F′` on the odd space is `F′` of the map on `𝒜₁ × ℂ`**: if `L` is the derivative of `Fmap` at `θ x`, then
`dFodd e x k = θ⁻¹ (L (θ k))`. -/
theorem coe_dFodd (hp : ∀ e, ParityPres ρ e) {e : ℝ} {x : EOdd ρ} {L : S ρ × ℂ →L[ℂ] S ρ × ℂ}
    (hL : HasFDerivAt (Fmap ρ e) L (thetaX ρ (x : XP ρ))) (k : EOdd ρ) :
    ((dFodd hp e x k : EOdd ρ) : XP ρ) = (thetaX ρ).symm (L (thetaX ρ (k : XP ρ))) := by
  have h1 := hasFDerivAt_Fx ρ hL
  obtain ⟨LV, hLV, hLVe⟩ := hasFDerivAt_subtype (V := Xodd ρ) (isClosed_Xodd ρ) x.2 h1 (hp e)
  have : dFodd hp e x = LV := hLV.fderiv
  rw [this, hLVe k]
  rfl

theorem dFgen_eq (e : ℝ) (x₀ : S ρ × ℂ) (Ê : S ρ) (dE : S ρ × ℂ →L[ℂ] S ρ) (h : S ρ × ℂ) (h2 : h.2 = 0) :
    dFgen ρ e x₀ Ê dE h = (h.1 - Aop ρ 0 e x₀.2 (deltaG x₀.2 x₀.1 Ê h.1 (dE h)),
      Alg.coef ((0 : ℕ), (1 : ℤ)) h.1 + Alg.coef ((0 : ℕ), (-1 : ℤ)) h.1) := by
  simp [dFgen, deltaG, h2]

theorem van_Aop {e : ℝ} {ω : ℂ} {n : ℕ} {f : S ρ} (hf : Van n f) : Van n (Aop ρ 0 e ω f) := by
  unfold Aop; exact Van.diagA _ hf

/-- **The columns at high powers** (the note's `high`, nk_point.py:348, without the rounding term): for a direction `k` of
order `m + 1` in `𝒜₁` (no `ω` part), an `X` that is the identity on the vectors of order `m` with no `ω` part, a field
contraction at `x` with the numbers `cn ≥ ‖c‖`, `Wn ≥ ‖cY‖`, `Gn ≥ ‖cZ‖` and `d0` with `‖dE k‖ ≤ d0 ‖k‖` (the program's `d0`):
`‖(1 − X dF) k‖ ≤ (1/(2m+1) + e)(cn²/ρ + d0 (cn Wn + ρ Gn)/(2(m+2))) ‖k‖`. For `m = J + 1` this is `high`. -/
theorem high_column (hp : ∀ e, ParityPres ρ e) {P : Set ℝ} {e : ℝ} (he0 : 0 ≤ e) {x : EOdd ρ} {E₀ : S ρ} {ε : ℝ}
    {q : NNReal} (hF : FieldContrE P e (thetaX ρ (x : XP ρ)) E₀ ε q) {ω : ℝ} (hω : ω ≠ 0)
    (hxω : (thetaX ρ (x : XP ρ)).2 = (ω : ℂ)) (X : EOdd ρ →L[ℂ] EOdd ρ) {m : ℕ}
    (hX : ∀ v : EOdd ρ, Van m (thetaX ρ (v : XP ρ)).1 → (thetaX ρ (v : XP ρ)).2 = 0 → X v = v)
    (k : EOdd ρ) (hk : Van (m + 1) (thetaX ρ (k : XP ρ)).1) (hk2 : (thetaX ρ (k : XP ρ)).2 = 0)
    {cn Wn Gn d0 : ℝ} (hc : ‖cOf ρ E₀‖ ≤ cn) (hW : ‖Wof ρ (thetaX ρ (x : XP ρ)).1 E₀‖ ≤ Wn)
    (hG : ‖Gof ρ (thetaX ρ (x : XP ρ)).2 (thetaX ρ (x : XP ρ)).1 E₀‖ ≤ Gn) (hd0 : 0 ≤ d0)
    (hdn : ∀ dE : S ρ × ℂ →L[ℂ] S ρ, HasFDerivAt (fun y : S ρ × ℂ => Efix ρ e y.2 y.1) dE (thetaX ρ (x : XP ρ)) →
      (∀ k, dE k - fderiv ℂ (PhiJ ρ e) (E₀, thetaX ρ (x : XP ρ)) (dE k, 0) =
        fderiv ℂ (PhiJ ρ e) (E₀, thetaX ρ (x : XP ρ)) (0, k)) →
      ‖dE (thetaX ρ (k : XP ρ))‖ ≤ d0 * ‖(thetaX ρ (k : XP ρ)).1‖) :
    ‖(ContinuousLinearMap.id ℂ (EOdd ρ) - X ∘L dFodd hp e x) k‖ ≤
      (1 / (2 * (m : ℝ) + 1) + e) * (cn ^ 2 / ρ + d0 * (cn * Wn + ρ * Gn) / (2 * ((m : ℝ) + 2))) *
        ‖(thetaX ρ (k : XP ρ)).1‖ := by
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

/-- The derivative of `Φ` in `Y` along `k₁` (`ω`, `E` fixed): `H[(1 + e₁ u E)(Y k₁ + e u Z B(ω)(c k₁))]`. -/
noncomputable def dPhiY (e : ℝ) (ω : ℂ) (Y k₁ E : S ρ) : S ρ :=
  Hop ρ 0 e ((1 + (e1 e : ℂ) • (uEl ρ * E)) *
    (Y * k₁ + (e : ℂ) • (uEl ρ * (Zof ρ ω Y E * Bop ρ 0 ω (cOf ρ E * k₁)))))

theorem hasDerivAt_Phi_Y (e : ℝ) (ω : ℂ) (Y k₁ E : S ρ) :
    HasDerivAt (fun t : ℂ => Phi ρ e ω (Y + t • k₁) E) (dPhiY e ω Y k₁ E) 0 := by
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

/-- `‖∂_EΦ‖ ≤ q` at the fixed point (from the Lipschitz constant of the contraction). -/
theorem norm_dEPhi_le {e : ℝ} {x₀ : S ρ × ℂ} {E₀ : S ρ} {ε : ℝ} {q : NNReal} (h : FieldContr e x₀ E₀ ε q) :
    ‖(fderiv ℂ (PhiJ ρ e) (E₀, x₀)).comp (ContinuousLinearMap.inl ℂ (S ρ) (S ρ × ℂ))‖ ≤ q := by
  have hdiff := differentiableAt_PhiJ (ρ := ρ) e (E₀, x₀) h.re
  have hAE : HasFDerivAt (fun E => PhiJ ρ e (E, x₀))
      ((fderiv ℂ (PhiJ ρ e) (E₀, x₀)).comp (ContinuousLinearMap.inl ℂ (S ρ) (S ρ × ℂ))) E₀ :=
    HasFDerivAt.comp (g := PhiJ ρ e) E₀ hdiff.hasFDerivAt ((hasFDerivAt_id E₀).prodMk (hasFDerivAt_const x₀ E₀))
  exact hAE.le_of_lipschitzOn (Metric.closedBall_mem_nhds E₀ h.ε_pos) h.contr.self_of_nhds.2

/-- **`∂_YΦ` along a direction `k = (k₁, 0)`**: `D (0, k) = dPhiY`. -/
theorem D_zero_k {e : ℝ} {x₀ : S ρ × ℂ} {E₀ : S ρ} {ε : ℝ} {q : NNReal} (h : FieldContr e x₀ E₀ ε q) {k : S ρ × ℂ}
    (hk2 : k.2 = 0) : fderiv ℂ (PhiJ ρ e) (E₀, x₀) (0, k) = dPhiY e x₀.2 x₀.1 k.1 E₀ := by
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

/-- **The program's `d0`** (nk_point.py `Norms.d0 = (Y1 + Z1 c/ρ)/(1 − q)`): `‖dE k‖ ≤ (y1 + z1 cn/ρ)/(1 − q) ‖k₁‖`, with
`y1 ≥ ‖(1 + e₁uE)Y‖` and `z1 ≥ ‖(1 + e₁uE)(e u Z)‖`. -/
theorem dE_norm {e : ℝ} {x₀ : S ρ × ℂ} {E₀ : S ρ} {ε : ℝ} {q : NNReal} (h : FieldContr e x₀ E₀ ε q)
    {ω : ℝ} (hω : ω ≠ 0) (hxω : x₀.2 = (ω : ℂ)) {dE : S ρ × ℂ →L[ℂ] S ρ}
    (hLeq : ∀ k, dE k - fderiv ℂ (PhiJ ρ e) (E₀, x₀) (dE k, 0) = fderiv ℂ (PhiJ ρ e) (E₀, x₀) (0, k)) {k : S ρ × ℂ}
    (hk2 : k.2 = 0) {y1 z1 cn : ℝ} (hy : ‖(1 + (e1 e : ℂ) • (uEl ρ * E₀)) * x₀.1‖ ≤ y1)
    (hz : ‖(1 + (e1 e : ℂ) • (uEl ρ * E₀)) * ((e : ℂ) • (uEl ρ * Zof ρ x₀.2 x₀.1 E₀))‖ ≤ z1)
    (hc : ‖cOf ρ E₀‖ ≤ cn) :
    ‖dE k‖ ≤ (y1 + z1 * cn / ρ) / (1 - q) * ‖k.1‖ := by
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

/-- **The columns at high powers from the norms of the fields alone** (`high`, nk_point.py:348, without the rounding term): with
`y1 ≥ ‖(1 + e₁uE)Y‖`, `z1 ≥ ‖(1 + e₁uE)(e u Z)‖`, `cn ≥ ‖c‖`, `Wn ≥ ‖cY‖`, `Gn ≥ ‖cZ‖` and `d0 = (y1 + z1 cn/ρ)/(1 − q)`:
`‖(1 − X dF) k‖ ≤ (1/(2m+1) + e)(cn²/ρ + d0 (cn Wn + ρ Gn)/(2(m+2))) ‖k‖` for `k` of order `m + 1` (`m = J + 1`). What is left is
that `X` is the identity on the vectors of order `m` with no `ω` part (`hX`: the program's `X′` is the identity outside the block). -/
theorem high_column_nums (hp : ∀ e, ParityPres ρ e) {P : Set ℝ} {e : ℝ} (he0 : 0 ≤ e) {x : EOdd ρ} {E₀ : S ρ} {ε : ℝ}
    {q : NNReal} (hF : FieldContrE P e (thetaX ρ (x : XP ρ)) E₀ ε q) {ω : ℝ} (hω : ω ≠ 0)
    (hxω : (thetaX ρ (x : XP ρ)).2 = (ω : ℂ)) (X : EOdd ρ →L[ℂ] EOdd ρ) {m : ℕ}
    (hX : ∀ v : EOdd ρ, Van m (thetaX ρ (v : XP ρ)).1 → (thetaX ρ (v : XP ρ)).2 = 0 → X v = v)
    (k : EOdd ρ) (hk : Van (m + 1) (thetaX ρ (k : XP ρ)).1) (hk2 : (thetaX ρ (k : XP ρ)).2 = 0)
    {cn Wn Gn y1 z1 : ℝ} (hc : ‖cOf ρ E₀‖ ≤ cn) (hW : ‖Wof ρ (thetaX ρ (x : XP ρ)).1 E₀‖ ≤ Wn)
    (hG : ‖Gof ρ (thetaX ρ (x : XP ρ)).2 (thetaX ρ (x : XP ρ)).1 E₀‖ ≤ Gn)
    (hy : ‖(1 + (e1 e : ℂ) • (uEl ρ * E₀)) * (thetaX ρ (x : XP ρ)).1‖ ≤ y1)
    (hz : ‖(1 + (e1 e : ℂ) • (uEl ρ * E₀)) * ((e : ℂ) • (uEl ρ * Zof ρ (thetaX ρ (x : XP ρ)).2 (thetaX ρ (x : XP ρ)).1 E₀))‖ ≤ z1) :
    ‖(ContinuousLinearMap.id ℂ (EOdd ρ) - X ∘L dFodd hp e x) k‖ ≤
      (1 / (2 * (m : ℝ) + 1) + e) * (cn ^ 2 / ρ + ((y1 + z1 * cn / ρ) / (1 - q)) * (cn * Wn + ρ * Gn) / (2 * ((m : ℝ) + 2))) *
        ‖(thetaX ρ (k : XP ρ)).1‖ := by
  have hρ : 0 < ρ := Fact.out
  have hq1 : 0 < 1 - (q : ℝ) := by linarith [hF.toFieldContr.q_lt]
  have hy0 : 0 ≤ y1 := (norm_nonneg _).trans hy
  have hz0 : 0 ≤ z1 := (norm_nonneg _).trans hz
  have hcn : 0 ≤ cn := (norm_nonneg _).trans hc
  refine high_column hp he0 hF hω hxω X hX k hk hk2 hc hW hG (d0 := (y1 + z1 * cn / ρ) / (1 - q)) (by positivity)
    (fun dE hdE hLeq => dE_norm hF.toFieldContr hω hxω hLeq hk2 hy hz hc)

end Final

end DSS.NKHigh
