import DSS.NKFinalSmooth
import DSS.NKBoxLocal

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

end DSS.NKHigh
